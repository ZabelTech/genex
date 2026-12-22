#!/usr/bin/env python3
"""Build data/snpedia.db for the MCP server from data/snpedia_mirror.sql.gz.

Two parts:
  1. Load the full SNPedia mirror dump into a queryable SQLite (snpedia_pages,
     snpedia_variants, snpedia_genotypes, snpedia_references, …). This backs
     `query_findings` (wiki content + cited PMIDs).
  2. Parse the wikitext in `snpedia_pages.raw_json` once into the derived table
     the `query_findings` match needs (magnitude/repute/summary and the SNP's
     StabilizedOrientation aren't columns in the mirror — they live in the
     `{{Genotype}}` / `{{Rsnum}}` templates):
        genotype_attrs(rsid, allele1, allele2, magnitude, repute, summary, orientation)
     (gene is NOT taken from SNPedia — it comes from dbSNP via build_gene_lookup.py.)

  build_snpedia_db.py                 # data/snpedia_mirror.sql.gz -> data/snpedia.db;
                                      # an existing DB is re-derived without the dump
  build_snpedia_db.py --force         # rebuild even if data/snpedia.db exists

Stdlib only (uses the system `sqlite3` CLI to load the dump robustly).
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sqlite3
import subprocess
import sys
import time

DUMP = "data/snpedia_mirror.sql.gz"
OUT = "data/snpedia.db"

# A SNPedia template body: {{Name |k=v |k=v ...}} — these two have no nested {{ }}.
_GENO_RE = re.compile(r"\{\{\s*Genotype\b(.*?)\}\}", re.S | re.I)
_RSNUM_RE = re.compile(r"\{\{\s*Rsnum\b(.*?)\}\}", re.S | re.I)
_GENOSET_RE = re.compile(r"\{\{\s*Genoset\b(.*?)\}\}", re.S | re.I)
_REDIRECT_RE = re.compile(r"#REDIRECT\s*\[\[\s*([^\]]+?)\s*\]\]", re.I)


def norm_gs(value: object) -> str | None:
    """A genoset id 'Gs100'/'gs100' -> 'gs100' (lowercase); None if not a genoset."""
    m = re.match(r"\s*gs(\d+)\s*$", str(value or ""), re.I)
    return f"gs{int(m.group(1))}" if m else None


def page_rsid(field: str | None, title: str | None) -> str | None:
    """The variant that a page describes. Templates may name an rsID by its bare digits.
    A title may not: the digits of 'I5000123(A;G)', a 23andMe ID, belong to another variant."""
    m = (re.fullmatch(r"(?:rs)?(\d+)", (field or "").strip(), re.I)
         or re.match(r"rs(\d+)\b", (title or "").strip(), re.I))
    return f"rs{int(m.group(1))}" if m else None


def template_fields(body: str) -> dict[str, str]:
    """Parse `|key=value` pairs from a template body (the text between {{Name and }})."""
    out: dict[str, str] = {}
    for part in body.split("|"):
        if "=" in part:
            k, v = part.split("=", 1)
            out[k.strip().lower()] = v.strip()
    return out


def _wiki_object(value: object) -> dict[object, object]:
    if not isinstance(value, dict):
        raise TypeError("expected an object in a SNPedia revision")
    return value


def wikitext(raw_json: str | bytes | bytearray | None) -> str | None:
    """Extract the first revision's legacy or main-slot wikitext."""
    if raw_json is None:
        return None
    try:
        page: object = json.loads(raw_json)
    except (json.JSONDecodeError, TypeError):
        return None
    revisions = _wiki_object(page).get("revisions")
    if not revisions:
        return None
    if not isinstance(revisions, list):
        raise TypeError("expected a list of SNPedia revisions")
    revision = _wiki_object(revisions[0])
    text = revision.get("*")
    if not text:
        slots = _wiki_object(revision.get("slots", {}))
        text = _wiki_object(slots.get("main", {})).get("*")
    if text is not None and not isinstance(text, str):
        raise TypeError("expected text in a SNPedia revision")
    return text


def load_dump(dump: str, out: str) -> None:
    """Load the .sql.gz mirror into `out` via `zcat | sqlite3` (robust, handles
    the dump's quoting natively). Only a complete load replaces `out`."""
    part = f"{out}.part"
    if os.path.exists(part):
        os.remove(part)
    print(f"Loading {dump} -> {out} (full mirror) ...", file=sys.stderr)
    # sqlite3 cannot tell a truncated dump from a short one, so zcat must succeed too.
    rc = subprocess.run(["bash", "-o", "pipefail", "-c", 'zcat "$1" | sqlite3 "$2"',
                         "load", dump, part]).returncode
    if rc != 0:
        raise SystemExit(f"ERROR: loading dump failed (rc={rc})")
    os.replace(part, out)


def derive(out: str) -> tuple[int, int]:
    """Parse wikitext into genotype_attrs (incl. orientation).
    Returns (n_genotype_attrs, n_with_orientation)."""
    conn = sqlite3.connect(out)
    try:
        conn.execute("PRAGMA journal_mode=OFF")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript("""
            DROP TABLE IF EXISTS genotype_attrs;
            DROP TABLE IF EXISTS rsid_gene;   -- superseded by gene_lookup (dbSNP)
            CREATE TABLE genotype_attrs (
                rsid TEXT, allele1 TEXT, allele2 TEXT,
                magnitude REAL, repute TEXT, summary TEXT, orientation TEXT);
        """)
        geno_raw: list[tuple] = []           # (rsid,a1,a2,mag,repute,summary)
        orient: dict[str, str | None] = {}   # rsid -> StabilizedOrientation (plus/minus/None)
        t0 = time.time()
        for title, raw in conn.execute("SELECT title, raw_json FROM snpedia_pages"):
            wt = wikitext(raw)
            if not wt:
                continue
            gm = _GENO_RE.search(wt)
            if gm:
                f = template_fields(gm.group(1))
                rsid = page_rsid(f.get("rsid"), title)
                if rsid:
                    mag = None
                    try:
                        mag = float(f["magnitude"]) if f.get("magnitude") else None
                    except ValueError:
                        mag = None
                    geno_raw.append((rsid, f.get("allele1"), f.get("allele2"),
                                     mag, f.get("repute"), f.get("summary")))
            rm = _RSNUM_RE.search(wt)
            if rm:
                f = template_fields(rm.group(1))
                rsid = page_rsid(f.get("rsid"), title)
                if rsid:
                    # Prefer StabilizedOrientation (relative to the current
                    # reference); fall back to Orientation. plus/minus or None.
                    o = (f.get("stabilizedorientation") or f.get("orientation")
                         or "").strip().lower()
                    orient[rsid] = o if o in ("plus", "minus") else None
        # attach each genotype's per-rsID orientation
        geno = [(*g, orient.get(g[0])) for g in geno_raw]
        n_orient = sum(1 for g in geno if g[6])
        conn.executemany("INSERT INTO genotype_attrs VALUES (?,?,?,?,?,?,?)", geno)
        conn.execute("CREATE INDEX idx_genoattr_rsid ON genotype_attrs(rsid)")
        conn.commit()
        print(f"  parsed {len(geno)} genotype attrs ({n_orient} with orientation) "
              f"in {time.time()-t0:.0f}s", file=sys.stderr)
        return len(geno), n_orient
    finally:
        conn.close()


def derive_genosets(out: str) -> int:
    """Parse SNPedia genosets into `genoset_attrs(genoset, magnitude, repute, summary,
    criteria)`. A genoset page ('Gs<n>') carries a {{Genoset|Magnitude|Repute|Summary}}
    template; its boolean rule lives on the 'Gs<n>/criteria' page (and/or/not over
    genotype/allele/genoset atoms). `/criteria` #REDIRECTs are followed. Returns the
    genoset count."""
    conn = sqlite3.connect(out)
    try:
        conn.execute("PRAGMA journal_mode=OFF")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript("""
            DROP TABLE IF EXISTS genoset_attrs;
            CREATE TABLE genoset_attrs (
                genoset TEXT PRIMARY KEY, magnitude REAL, repute TEXT,
                summary TEXT, criteria TEXT);
        """)
        attrs: dict[str, tuple] = {}   # gsid -> (magnitude, repute, summary) (templated)
        crit_wt: dict[str, str] = {}   # 'gs<n>/criteria' (lower) -> wikitext
        seen: set[str] = set()         # genoset pages that exist and aren't redirects
        for title, raw in conn.execute("SELECT title, raw_json FROM snpedia_pages"):
            t = (title or "").strip()
            if t.lower().endswith("/criteria"):
                wt = wikitext(raw)
                if wt is not None:
                    crit_wt[t.lower()] = wt.strip()
                continue
            gs = norm_gs(t)
            if not gs:
                continue
            wt = (wikitext(raw) or "").strip()
            if _REDIRECT_RE.match(wt):        # page-level alias -> skip (canonical kept)
                continue
            seen.add(gs)
            m = _GENOSET_RE.search(wt)        # the {{Genoset}} template is OPTIONAL:
            if m:                             # some real genosets (e.g. Gs222) lack it
                f = template_fields(m.group(1))
                try:
                    mag = float(f["magnitude"]) if f.get("magnitude") else None
                except ValueError:
                    mag = None
                attrs[gs] = (mag, f.get("repute"), f.get("summary"))

        def resolve(key: str, seen_keys: tuple = ()) -> str | None:
            wt = crit_wt.get(key)
            if wt is None or key in seen_keys:
                return None
            r = _REDIRECT_RE.match(wt) or _REDIRECT_RE.search(wt[:80])
            if r:
                return resolve(r.group(1).strip().lower(), seen_keys + (key,))
            return wt

        # Include every genoset that has EITHER a parseable rule (>=1 rs/gs/i atom)
        # OR template attrs — so atleast-only / template-less genosets are not lost.
        # Page-redirect aliases and empty/deprecated/removed stubs are excluded.
        rows = []
        for gs in sorted(seen):
            crit = resolve(f"{gs}/criteria")
            if crit and not re.search(r"(?:rs|gs|i)\d", crit, re.I):
                crit = None               # comment/placeholder, not a real rule
            if crit is None and gs not in attrs:
                continue
            mag, rep, summ = attrs.get(gs, (None, None, None))
            rows.append((gs, mag, rep, summ, crit))
        conn.executemany("INSERT OR REPLACE INTO genoset_attrs VALUES (?,?,?,?,?)", rows)
        conn.commit()
        n_crit = sum(1 for r in rows if r[4])
        print(f"  parsed {len(rows)} genosets ({n_crit} with criteria)",
              file=sys.stderr)
        return len(rows)
    finally:
        conn.close()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build data/snpedia.db for the MCP server.")
    ap.add_argument("--dump", default=DUMP)
    ap.add_argument("-o", "--output", default=OUT)
    ap.add_argument("--force", action="store_true",
                    help="reload the dump even if the output DB exists")
    args = ap.parse_args(argv)

    if args.force or not os.path.exists(args.output):
        if not os.path.exists(args.dump):
            print(f"ERROR: dump not found: {args.dump}", file=sys.stderr)
            return 1
        load_dump(args.dump, args.output)
    else:
        print(f"Using existing {args.output}; re-deriving tables. "
              f"(--force to reload the dump)", file=sys.stderr)
    n_geno, n_orient = derive(args.output)
    n_gs = derive_genosets(args.output)
    try:
        import build_pop_freq
        n_pf = build_pop_freq.build_pop_freq(args.output)
    except Exception as e:  # noqa: BLE001 — pop_freq is optional (frequency annotation)
        print(f"WARNING: could not build pop_freq: {e}", file=sys.stderr)
        n_pf = 0
    # Build the FTS5 relevance index over the extracted wikitext (after pages /
    # genotype_attrs), so query_findings ranks by relevance and
    # matches prose, not raw_json (relevance-ranking spec §4). Optional — a build
    # failure leaves the LIKE fallback intact.
    try:
        import build_search_index
        n_fts = build_search_index.build_snpedia_index(args.output)
        print(f"  snpedia_fts: indexed {n_fts:,} pages", file=sys.stderr)
    except Exception as e:  # noqa: BLE001 — index optional (LIKE fallback)
        print(f"WARNING: could not build snpedia_fts: {e}", file=sys.stderr)
    sz = os.path.getsize(args.output) / 1e6
    print(f"Done: {args.output} ({sz:.0f} MB) — {n_geno:,} genotype attrs "
          f"({n_orient:,} with orientation), {n_gs:,} genosets, "
          f"{n_pf:,} pop-freq rsIDs.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
