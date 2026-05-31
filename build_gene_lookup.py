#!/usr/bin/env python3
"""Build the authoritative rsID -> gene lookup table from the dbSNP cache.

dbSNP's INFO/GENEINFO field (`SYMBOL:GENEID|SYMBOL2:GENEID2`) is the canonical
gene assignment per rsID. This scans the dbSNP VCF once, keeping only the rsIDs
present in data/snpedia.db's `genotype_attrs` (the universe of possible findings),
and writes
    gene_lookup(rsid TEXT PRIMARY KEY, gene TEXT)
into data/snpedia.db. `query_findings` then resolves `gene` by a single JOIN, so
the SAME source backs both filtering and display (mcp.spec.md §7.2).

Server-side filtering via `bcftools -i 'ID=@file'` means only matching records
reach Python; the scan itself is ~15-20 min over the 26 GB cache.

  build_gene_lookup.py
  build_gene_lookup.py --dbsnp ref/dbsnp_GRCh37_chr.vcf.gz --snpedia data/snpedia.db

Requires bcftools. Stdlib only otherwise.
"""

from __future__ import annotations

import argparse
import os
import sqlite3
import subprocess
import sys
import tempfile
import time

DBSNP = "ref/dbsnp_GRCh37_chr.vcf.gz"
SNPEDIA = "data/snpedia.db"


def gene_symbol(geneinfo_value: str) -> str | None:
    """First gene symbol from a GENEINFO field value (`SYMBOL:ID|…`), or None."""
    if not geneinfo_value or geneinfo_value == ".":
        return None
    return geneinfo_value.split("|")[0].split(":")[0] or None


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build rsID->gene from dbSNP GENEINFO.")
    ap.add_argument("--dbsnp", default=DBSNP)
    ap.add_argument("--snpedia", default=SNPEDIA)
    args = ap.parse_args(argv)
    for p in (args.dbsnp, args.snpedia):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            return 1

    conn = sqlite3.connect(args.snpedia, timeout=120)
    try:
        rsids = [r[0] for r in conn.execute(
            "SELECT DISTINCT rsid FROM genotype_attrs WHERE rsid IS NOT NULL")]
        print(f"Resolving genes for {len(rsids):,} rsIDs from {args.dbsnp} ...",
              file=sys.stderr)
        idfile = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
        try:
            idfile.write("\n".join(rsids))
            idfile.close()
            t0 = time.time()
            proc = subprocess.Popen(
                ["bcftools", "query", "-i", f"ID=@{idfile.name}",
                 "-f", "%ID\t%INFO/GENEINFO\n", args.dbsnp],
                stdout=subprocess.PIPE, text=True)
            conn.executescript(
                "DROP TABLE IF EXISTS gene_lookup;"
                "CREATE TABLE gene_lookup (rsid TEXT PRIMARY KEY, gene TEXT);")
            batch: list[tuple] = []
            n = 0
            for line in proc.stdout:
                rsid, _, value = line.rstrip("\n").partition("\t")
                g = gene_symbol(value)
                if g:
                    batch.append((rsid, g))
                    n += 1
                    if len(batch) >= 5000:
                        conn.executemany(
                            "INSERT OR IGNORE INTO gene_lookup VALUES (?,?)", batch)
                        batch.clear()
            if batch:
                conn.executemany(
                    "INSERT OR IGNORE INTO gene_lookup VALUES (?,?)", batch)
            rc = proc.wait()
            conn.commit()
            if rc != 0:
                print(f"WARNING: bcftools exited {rc}", file=sys.stderr)
            stored = conn.execute("SELECT count(*) FROM gene_lookup").fetchone()[0]
        finally:
            os.unlink(idfile.name)
        print(f"Done: {stored:,} distinct rsID->gene ({n:,} dbSNP records) in "
              f"{time.time()-t0:.0f}s -> {args.snpedia} (gene_lookup)", file=sys.stderr)
        return 0
    finally:
        conn.close()


if __name__ == "__main__":
    sys.exit(main())
