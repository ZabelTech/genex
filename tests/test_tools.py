"""Hermetic tests for the genoscope-mcp local tools.

Builds tiny fixture SQLite DBs in a temp dir and points the server at them via the
GENOME_DB / SNPEDIA_DB / PUBMED_DB env vars — so these never touch the real
/data files or the running server, and they exercise the lazy per-call path
resolution (config.py). Stdlib only (unittest); run with:

    python -m unittest tests.test_tools        # or: pytest tests/
"""

from __future__ import annotations

import asyncio
import json
import os
import sqlite3
import tempfile
import unittest

from mcp_server.schemas import (ErrorOut, FindingsOut, LiteratureOut,
                                SnpediaPageOut, SnpediaSearchOut, VariantOut)
from mcp_server.tools import (query_findings, query_variant, search_literature,
                              search_snpedia)


def run(coro):
    return asyncio.run(coro)


def _build_genome(path):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
            rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
            dp INTEGER, gq INTEGER, info TEXT);
        CREATE INDEX idx_rsid ON variants(rsid);
        CREATE INDEX idx_pos ON variants(chrom,pos);
    """)
    c.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                  "VALUES (?,?,?,?,?,?,?,?,?,?)", [
        ("3", 8762685, "rs53576", "A", "G", 60.0, "PASS", "1/1", 40, 99),   # G/G
        ("1", 11796321, "rs1801133", "C", "T", 55.0, "PASS", "0/1", 35, 80),  # C/T
        ("2", 100, "rs_nocall", "A", "G", 10.0, "PASS", "./.", 5, 10),       # dropped
        ("5", 500, "rs99999", "C", "T", 50.0, "PASS", "1/1", 30, 70),       # T/T (plus)
        ("7", 700, "rs55555", "A", "T", 50.0, "PASS", "0/0", 30, 70),       # A/A palindromic
        ("8", 800, "rs66666", "A", "T", 50.0, "PASS", "0/0", 30, 70),       # A/A palindromic
    ])
    c.commit(); c.close()


def _build_snpedia(path):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE genotype_attrs (rsid TEXT, allele1 TEXT, allele2 TEXT,
            magnitude REAL, repute TEXT, summary TEXT, orientation TEXT);
        CREATE TABLE snpedia_pages (page_id INTEGER, title TEXT, fetched_at TEXT,
            raw_json TEXT);
        CREATE TABLE snpedia_references (page_id INTEGER, pmid TEXT);
        CREATE TABLE gene_lookup (rsid TEXT PRIMARY KEY, gene TEXT);
    """)
    # gene comes solely from the dbSNP GENEINFO lookup table
    c.executemany("INSERT INTO gene_lookup VALUES (?,?)", [
        ("rs53576", "OXTR"), ("rs1801133", "MTHFR"),
    ])
    c.executemany("INSERT INTO genotype_attrs VALUES (?,?,?,?,?,?,?)", [
        ("rs53576", "G", "G", 2.5, "Good", "Optimistic and empathetic", "plus"),
        ("rs53576", "A", "A", 2.8, "Bad", "Less empathetic", "plus"),      # user G/G -> no match
        ("rs1801133", "C", "T", 2.2, "Bad", "MTHFR reduced folate", "plus"),
        # non-palindromic strand flip: minus (A;A) complements to plus (T;T) = user
        ("rs99999", "A", "A", 3.0, "Bad", "non-palindromic strand flip", "minus"),
        # palindromic A/T, same strand: (A;A) is the user; (T;T) plus must NOT match A/A
        ("rs55555", "A", "A", 2.0, "Good", "palindromic homozygote A", "plus"),
        ("rs55555", "T", "T", 5.0, "Bad", "palindromic homozygote T", "plus"),
        # palindromic A/T strand flip: minus (T;T) complements to plus (A;A) = user
        ("rs66666", "T", "T", 4.0, "Bad", "palindromic flip, minus == plus A;A", "minus"),
    ])
    raw = json.dumps({"pageid": 7, "title": "Rs53576",
                      "revisions": [{"*": "{{Rsnum|rsid=53576|Gene=OXTR}}\n"
                                          "The oxytocin receptor gene."}]})
    c.execute("INSERT INTO snpedia_pages VALUES (?,?,?,?)",
              (7, "Rs53576", "2025-01-01T00:00:00Z", raw))
    c.execute("INSERT INTO snpedia_references VALUES (?,?)", (7, "20724662"))
    c.commit(); c.close()


def _build_pubmed(path):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE articles (pmid TEXT PRIMARY KEY, title TEXT, abstract TEXT,
            journal TEXT, year INTEGER, doi TEXT, pmcid TEXT);
        CREATE TABLE authors (pmid TEXT, ord INTEGER, last_name TEXT,
            initials TEXT);
    """)
    c.execute("INSERT INTO articles VALUES (?,?,?,?,?,?,?)",
              ("123", "Oxytocin receptor gene and empathy", "studies of rs53576",
               "J Test", 2020, "10.x/y", "PMC1"))
    c.execute("INSERT INTO articles VALUES (?,?,?,?,?,?,?)",
              ("124", "Unrelated paper", "nothing here", "J Other", 2019, None, None))
    c.execute("INSERT INTO authors VALUES (?,?,?,?)", ("123", 1, "Smith", "J"))
    c.commit(); c.close()


class ToolTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="genoscope-test-")
        cls.genome = os.path.join(cls.tmp, "genome.db")
        cls.snpedia = os.path.join(cls.tmp, "snpedia.db")
        cls.pubmed = os.path.join(cls.tmp, "pubmed.db")
        _build_genome(cls.genome)
        _build_snpedia(cls.snpedia)
        _build_pubmed(cls.pubmed)
        os.environ["GENOME_DB"] = cls.genome
        os.environ["SNPEDIA_DB"] = cls.snpedia
        os.environ["PUBMED_DB"] = cls.pubmed

    # ── query_variant ──
    def test_variant_by_rsid(self):
        v = run(query_variant(rsid="rs53576"))
        self.assertIsInstance(v, VariantOut)
        self.assertEqual((v.chrom, v.gt, v.filter), ("3", "1/1", "PASS"))

    def test_variant_by_position(self):
        v = run(query_variant(chrom="1", pos=11796321))
        self.assertEqual(v.rsid, "rs1801133")

    def test_variant_not_found_is_structured_error(self):
        e = run(query_variant(rsid="rs999999"))
        self.assertIsInstance(e, ErrorOut)
        self.assertEqual(e.error_type, "not_found")
        self.assertEqual(e.entity, "variant")

    def test_variant_requires_input(self):
        e = run(query_variant())
        self.assertIsInstance(e, ErrorOut)

    # ── query_findings (live allele match) ──
    def test_findings_match_direct_strand(self):
        f = run(query_findings(rsid="rs53576"))
        self.assertIsInstance(f, FindingsOut)
        self.assertEqual(f.total_matches, 1)          # only the (G;G) entry matches
        hit = f.findings[0]
        self.assertEqual((hit.genotype, hit.repute, hit.gene), ("(G;G)", "Good", "OXTR"))
        self.assertEqual(hit.magnitude, 2.5)

    def test_findings_opposite_strand_match(self):
        # non-palindromic flip: user T/T (plus); SNPedia (A;A) minus complements to
        # plus (T;T) -> must match. (StabilizedOrientation makes this deterministic.)
        f = run(query_findings(rsid="rs99999"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual(f.findings[0].genotype, "(A;A)")

    def test_findings_palindromic_no_false_positive(self):
        # A/T SNP, user A/A (plus). SNPedia has (A;A) and (T;T) BOTH on plus. Only
        # (A;A) is the user's genotype; (T;T) must NOT match. (The old try-both
        # reverse-complement matched (T;T) too — a false positive.)
        f = run(query_findings(rsid="rs55555"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual(f.findings[0].genotype, "(A;A)")
        self.assertNotIn("(T;T)", [x.genotype for x in f.findings])

    def test_findings_palindromic_strand_flip_recovered(self):
        # A/T SNP, user A/A (plus). SNPedia (T;T) on MINUS complements to plus (A;A)
        # = user -> must match. Only StabilizedOrientation recovers this; a
        # palindrome-skip guard would miss it (a false negative).
        f = run(query_findings(rsid="rs66666"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual(f.findings[0].genotype, "(T;T)")

    def test_gene_symbol_parser(self):
        import build_gene_lookup as b
        self.assertEqual(b.gene_symbol("TAB2:23118|FOO:9"), "TAB2")
        self.assertIsNone(b.gene_symbol("."))
        self.assertIsNone(b.gene_symbol(""))

    def test_findings_gene_filter(self):
        f = run(query_findings(gene="MTHFR"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual(f.findings[0].rsid, "rs1801133")

    def test_findings_magnitude_filter_excludes(self):
        self.assertEqual(run(query_findings(min_magnitude=9)).total_matches, 0)

    def test_findings_bad_order_by(self):
        self.assertIsInstance(run(query_findings(order_by="nope")), ErrorOut)

    # ── search_snpedia ──
    def test_snpedia_by_rsid(self):
        r = run(search_snpedia(rsid="rs53576"))
        self.assertIsInstance(r, SnpediaPageOut)
        self.assertIn("oxytocin", r.content.lower())
        self.assertIn("20724662", r.pmids)

    def test_snpedia_keyword(self):
        r = run(search_snpedia(keyword="oxytocin"))
        self.assertIsInstance(r, SnpediaSearchOut)
        self.assertTrue(any(m.rsid == "rs53576" for m in r.matches))

    # ── search_literature (local PubMed) ──
    def test_literature(self):
        r = run(search_literature(query="oxytocin"))
        self.assertIsInstance(r, LiteratureOut)
        self.assertEqual(r.total_matches, 1)
        a = r.articles[0]
        self.assertEqual((a.pmid, a.has_fulltext, a.authors), ("123", True, ["Smith J"]))

    # ── lazy path resolution (config) ──
    def test_genome_db_resolved_lazily(self):
        # repoint mid-process; tools must pick it up without reimport/restart
        prev = os.environ["GENOME_DB"]
        os.environ["GENOME_DB"] = os.path.join(self.tmp, "does_not_exist.db")
        try:
            e = run(query_variant(rsid="rs53576"))
            self.assertIsInstance(e, ErrorOut)
            self.assertEqual(e.entity, "genome")     # missing file -> structured not_found
        finally:
            os.environ["GENOME_DB"] = prev
        # restored: works again
        self.assertIsInstance(run(query_variant(rsid="rs53576")), VariantOut)


if __name__ == "__main__":
    unittest.main()
