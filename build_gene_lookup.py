#!/usr/bin/env python3
"""Build the authoritative rsID -> gene and rsID -> GRCh37 locus tables from dbSNP.

dbSNP's INFO/GENEINFO field (`SYMBOL:GENEID|SYMBOL2:GENEID2`) is the canonical
gene assignment per rsID. This scans the dbSNP VCF once, keeping only the rsIDs
present in data/snpedia.db's `genotype_attrs` (the universe of possible findings),
and writes
    gene_lookup(rsid TEXT PRIMARY KEY, gene TEXT)
    snpedia_loci(rsid TEXT, chrom TEXT, pos INTEGER, ref TEXT, alt TEXT,
                 PRIMARY KEY(rsid,chrom,pos,ref,alt))
into data/snpedia.db. `query_findings` resolves `gene` by a single JOIN (so the
SAME source backs filtering and display), and joins SNPedia genotypes to the
genome by GRCh37 position via `snpedia_loci` — robust to co-located records and
merges where the genome's assigned rsID differs from SNPedia's (mcp.spec.md §7.2).
`ref`/`alt` are kept (in the PK, so an rsID's multiple dbSNP records are all
retained) so `query_variant`'s position fallback can drop allele-incompatible
co-located variants. dbSNP is GRCh37, same build as the genome, so no liftover.

Server-side filtering via `bcftools -i 'ID=@file'` means only matching records
reach Python; the scan itself is ~15-20 min over the 26 GB cache.

  build_gene_lookup.py
  build_gene_lookup.py --dbsnp ref/dbsnp_GRCh37_chr.vcf.gz --snpedia data/snpedia.db

Both tables are replaced in one transaction after bcftools succeeds.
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
from collections.abc import Iterable
from contextlib import closing
from pathlib import Path

DBSNP = "ref/dbsnp_GRCh37_chr.vcf.gz"
SNPEDIA = "data/snpedia.db"


MAX_SYMBOLS = 4


def gene_symbol(geneinfo_value: str) -> str | None:
    """EVERY gene symbol from a GENEINFO field value (`SYMBOL:ID|…`), joined with `/` in
    file order, duplicates removed, at most `MAX_SYMBOLS`; or None.

    Keeping only the first symbol (the behaviour before claim-evidence D30) hid a serious
    gene listed second: dbSNP writes `LOC100996442:100996442|BRCA1:672` for variants in an
    overlapping locus, so `discover`'s `sensitivity` gene rule — which is what holds a
    BRCA1 finding out of the default deck — never saw the symbol that matters. Downstream
    readers split this on non-alphanumerics (`discovery._gene_tokens`), so a composite value
    is matched symbol by symbol and the same convention as the curated panel's
    `HERC2/OCA2` is used for display."""
    if not geneinfo_value or geneinfo_value == ".":
        return None
    syms = []
    for part in geneinfo_value.split("|"):
        sym = part.split(":")[0].strip()
        if sym and sym not in syms:
            syms.append(sym)
    return "/".join(syms[:MAX_SYMBOLS]) or None


def _load_rows(conn: sqlite3.Connection, stdout: Iterable[str]) -> int:
    genes: list[tuple[str, str]] = []
    loci: list[tuple[str, str, int, str, str]] = []

    def flush() -> None:
        conn.executemany("INSERT OR IGNORE INTO gene_lookup VALUES (?,?)", genes)
        conn.executemany("INSERT OR IGNORE INTO snpedia_loci VALUES (?,?,?,?,?)", loci)
        genes.clear()
        loci.clear()

    n = 0
    for n, line in enumerate(stdout, start=1):
        parts = line.rstrip("\n").split("\t")
        if len(parts) != 6:
            raise ValueError(f"bcftools output line {n}: expected 6 fields, got {len(parts)}")
        rsid, chrom, pos, ref, alt, value = parts
        try:
            position = int(pos)
        except ValueError as exc:
            raise ValueError(f"bcftools output line {n}: invalid POS {pos!r}") from exc
        if not 1 <= position < 2**63:
            raise ValueError(f"bcftools output line {n}: POS {pos!r} outside the 1-based "
                             "SQLite INTEGER range")
        loci.append((rsid, chrom, position, ref, alt))
        gene = gene_symbol(value)
        if gene:
            genes.append((rsid, gene))
        if len(loci) >= 5000:
            flush()
    if loci:
        flush()
    return n


def _replace_lookups(conn: sqlite3.Connection, dbsnp: str,
                     idfile: Path) -> tuple[int, int, int]:
    with conn:
        with subprocess.Popen(
                ["bcftools", "query", "-i", f"ID=@{idfile}",
                 "-f", "%ID\t%CHROM\t%POS\t%REF\t%ALT\t%INFO/GENEINFO\n", dbsnp],
                stdout=subprocess.PIPE, text=True) as proc:
            try:
                # executescript would commit a transaction opened before the call.
                conn.executescript(
                    "BEGIN IMMEDIATE;"
                    "DROP TABLE IF EXISTS gene_lookup;"
                    "CREATE TABLE gene_lookup (rsid TEXT PRIMARY KEY, gene TEXT);"
                    "DROP TABLE IF EXISTS snpedia_loci;"
                    "CREATE TABLE snpedia_loci "
                    "(rsid TEXT, chrom TEXT, pos INTEGER, ref TEXT, alt TEXT, "
                    "PRIMARY KEY(rsid,chrom,pos,ref,alt));")
                assert proc.stdout is not None  # Popen was opened with stdout=PIPE.
                n = _load_rows(conn, proc.stdout)
                if (rc := proc.wait()) != 0:
                    raise subprocess.CalledProcessError(rc, proc.args)
                n_genes = conn.execute("SELECT count(*) FROM gene_lookup").fetchone()[0]
                n_loci = conn.execute("SELECT count(*) FROM snpedia_loci").fetchone()[0]
                return n_genes, n_loci, n
            finally:
                # Parse and SQLite errors can occur while bcftools is still producing rows.
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build rsID->gene from dbSNP GENEINFO.")
    ap.add_argument("--dbsnp", default=DBSNP)
    ap.add_argument("--snpedia", default=SNPEDIA)
    args = ap.parse_args(argv)
    for p in (args.dbsnp, args.snpedia):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            return 1

    try:
        with closing(sqlite3.connect(args.snpedia, timeout=120)) as conn:
            rsids = [r[0] for r in conn.execute(
                "SELECT DISTINCT rsid FROM genotype_attrs WHERE rsid IS NOT NULL")]
            print(f"Resolving genes for {len(rsids):,} rsIDs from {args.dbsnp} ...",
                  file=sys.stderr)
            with tempfile.TemporaryDirectory() as workdir:
                idfile = Path(workdir) / "rsids.txt"
                idfile.write_text("\n".join(rsids), encoding="utf-8")
                t0 = time.time()
                n_genes, n_loci, n = _replace_lookups(conn, args.dbsnp, idfile)
    except subprocess.CalledProcessError as e:
        print(f"ERROR: bcftools exited {e.returncode}", file=sys.stderr)
        return 1
    except (OSError, sqlite3.Error, ValueError) as e:
        print(f"ERROR: could not build gene lookup for {args.snpedia}: {e}", file=sys.stderr)
        return 1

    print(f"Done: {n_genes:,} rsID->gene, {n_loci:,} rsID->locus rows "
          f"({n:,} dbSNP records) in {time.time()-t0:.0f}s -> {args.snpedia} "
          f"(gene_lookup, snpedia_loci)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
