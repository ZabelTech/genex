#!/usr/bin/env python3
"""Build data/snpedia.db's `pop_freq` from SNPedia's {{population diversity}} blocks
(ancestry-frequencies.spec). Each such block gives per-HapMap-population GENOTYPE
frequencies (geno1/2/3 percentages for CEU, JPT, YRI, ...). We:

  - convert the genotype labels to the PLUS strand (reverse-complement single-base
    alleles when the page's StabilizedOrientation is 'minus'), so the genome can be
    matched directly (the genome is plus-strand);
  - aggregate the HapMap cohorts into 1000G-style superpopulations (AFR/AMR/EAS/
    EUR/SAS) by averaging the cohorts that have data;
  - store one row per (rsid, superpopulation, plus-strand sorted genotype, freq).

This is the LOCAL counterpart to the deferred external gnomAD lookup (mcp.spec.md
§17) — no new data is downloaded; it reuses the already-mirrored SNPedia content.

    build_pop_freq.py [data/snpedia.db]

Stdlib only.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sqlite3
import sys

# HapMap population code -> 1000G-style superpopulation.
_SUPERPOP = {
    "CEU": "EUR", "TSI": "EUR",
    "HCB": "EAS", "JPT": "EAS", "CHB": "EAS", "CHD": "EAS",
    "YRI": "AFR", "ASW": "AFR", "LWK": "AFR", "MKK": "AFR",
    "GIH": "SAS",
    "MEX": "AMR",
}
_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
_POPDIV_RE = re.compile(r"\{\{\s*population diversity(.*?)\}\}", re.S | re.I)
_ORIENT_RE = re.compile(r"\b((?:Stabilized)?Orientation)\s*=\s*(\w+)", re.I)
_RSID_RE = re.compile(r"(?:rs)?(\d+)$", re.I)


def _wikitext(raw_json):
    try:
        j = json.loads(raw_json)
    except (json.JSONDecodeError, TypeError):
        return None
    revs = j.get("revisions") or []
    if not revs:
        return None
    r = revs[0]
    return r.get("*") or r.get("slots", {}).get("main", {}).get("*")


def _norm_rsid(title):
    m = _RSID_RE.fullmatch((title or "").strip())
    return f"rs{int(m.group(1))}" if m else None


def _plus_genotype(label, orientation):
    """A genotype label like '(C;T)' -> a plus-strand, allele-sorted key 'C;T'.
    Single-base alleles are reverse-complemented when orientation is 'minus'
    (matching _alleles_match's convention); indels are left as-is. None if unparsable."""
    m = re.search(r"\(?\s*([A-Za-z-]+)\s*;\s*([A-Za-z-]+)\s*\)?", label)
    if not m:
        return None
    a, b = m.group(1).upper(), m.group(2).upper()
    if orientation == "minus" and a in _COMP and b in _COMP:
        a, b = _COMP[a], _COMP[b]
    return ";".join(sorted((a, b)))


def _parse_block(body):
    """Parse a {{population diversity}} body into (geno_labels, {pop: [f1,f2,f3]}).
    Percentages -> fractions; a population row of all zeros means 'no data' (dropped)."""
    genos = {}
    for k in ("geno1", "geno2", "geno3", "geno4"):
        mm = re.search(rf"{k}\s*=\s*([^|\n}}]+)", body)
        if mm:
            genos[k] = mm.group(1).strip()
    # Labels and percentages are positional. Compacting either list on a missing
    # cell assigns the frequency to a different genotype.
    ordered = [genos.get(f"geno{i}") for i in range(1, len(genos) + 1)]
    if not all(ordered):
        return [], {}
    pops = {}
    for line in body.splitlines():
        parts = [p.strip() for p in line.strip().strip("|").split("|")]
        if parts[0] not in _SUPERPOP or len(parts) != len(ordered) + 1:
            continue
        try:
            nums = [float(p) for p in parts[1:]]
        except ValueError:
            continue
        if all(0 <= n <= 100 for n in nums) and sum(nums) > 0:
            pops[parts[0]] = [n / 100.0 for n in nums]
    return ordered, pops


def build_pop_freq(path: str) -> int:
    conn = sqlite3.connect(path)
    try:
        rows = []
        for title, raw in conn.execute("SELECT title, raw_json FROM snpedia_pages"):
            rsid = _norm_rsid(title)
            if not rsid:
                continue
            wt = _wikitext(raw)
            if not wt:
                continue
            m = _POPDIV_RE.search(wt)
            if not m:
                continue
            # Match genotype_attrs even when the legacy field appears first.
            fields = {k.lower(): v.lower() for k, v in _ORIENT_RE.findall(wt)}
            orientation = fields.get("stabilizedorientation") or fields.get("orientation")
            labels, pops = _parse_block(m.group(1))
            if not labels or not pops:
                continue
            plus = [_plus_genotype(l, orientation) for l in labels]
            # aggregate cohorts -> superpopulations (mean of available cohorts)
            agg: dict[str, list[list[float]]] = {}
            for pop, freqs in pops.items():
                agg.setdefault(_SUPERPOP[pop], []).append(freqs)
            for sp, vecs in agg.items():
                by_geno: dict[str, float] = {}
                for i, g in enumerate(plus):
                    if not g:
                        continue
                    mean = sum(v[i] for v in vecs) / len(vecs)
                    by_geno[g] = by_geno.get(g, 0.0) + mean   # merge if labels collide
                for g, f in by_geno.items():
                    rows.append((rsid, sp, g, round(f, 4)))
        # Decode the source before acquiring the write lock. Keep the table,
        # its rows and the index in a single rollback-capable transaction.
        conn.executescript("""
            BEGIN IMMEDIATE;
            DROP TABLE IF EXISTS pop_freq;
            CREATE TABLE pop_freq (
                rsid TEXT, population TEXT, genotype TEXT, freq REAL,
                PRIMARY KEY (rsid, population, genotype));
        """)
        conn.executemany("INSERT OR REPLACE INTO pop_freq VALUES (?,?,?,?)", rows)
        conn.execute("CREATE INDEX idx_popfreq_rsid ON pop_freq(rsid)")
        conn.commit()
        n_rsid = len({r[0] for r in rows})
        print(f"  pop_freq: {len(rows):,} rows over {n_rsid:,} rsIDs", file=sys.stderr)
        return n_rsid
    finally:
        conn.close()


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="Build pop_freq from SNPedia population-diversity blocks.")
    ap.add_argument("path", nargs="?", default="data/snpedia.db",
                    help="snpedia.db to populate (default data/snpedia.db)")
    args = ap.parse_args(argv)
    if not os.path.exists(args.path):
        print(f"ERROR: snpedia DB not found: {args.path}", file=sys.stderr)
        return 1
    build_pop_freq(args.path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
