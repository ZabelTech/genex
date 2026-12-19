"""Test the position-aware co-located rsID expansion in rsid_to_pmid.py.

Builds tiny fixture DBs (a genome variants table + a snpedia_loci table) and checks
that colocated_rsids() recovers exactly the canonical SNPedia rsIDs the genome
carries at a locus but keys under a different rsID — the ACTN3-style drop — while
correctly excluding allele-incompatible co-located records, rsIDs the genome already
keys, and loci the genome doesn't carry. Stdlib only:

    python -m unittest tests.test_rsid_to_pmid
"""

from __future__ import annotations

import os
import sqlite3
import tempfile
import unittest

from unittest.mock import patch

from tests.test_variant_identity import CATALOG_SCHEMA
from rsid_to_pmid import colocated_rsids, query_dbsnp


def _build_genome(path):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE variants (chrom TEXT, pos INTEGER, rsid TEXT, ref TEXT,
            alt TEXT);
        CREATE INDEX idx_pos ON variants(chrom,pos);
        CREATE INDEX idx_rsid ON variants(rsid);
    """)
    c.execute("CREATE TABLE meta(key, value)")
    c.executescript(CATALOG_SCHEMA)
    c.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt) VALUES (?,?,?,?,?)", [
        # ACTN3 R577X site: genome keys the co-located INDEL rsID, plus a decoy indel.
        ("11", 66328095, "rs1857733425", "T", "C"),   # the real SNV, wrong rsID
        ("11", 66328095, "rs_indel", "T", "TA"),       # co-located indel (decoy)
        # A SNPedia locus the genome keys under its OWN canonical rsID -> not co-located.
        ("5", 500, "rs99999", "C", "T"),
        # A site where the genome's allele differs from SNPedia's -> not allele-compatible.
        ("6", 600, "rs_other", "A", "C"),
    ])
    c.commit(); c.close()


def _build_loci(path):
    c = sqlite3.connect(path)
    c.execute("CREATE TABLE snpedia_loci (rsid TEXT, chrom TEXT, pos INTEGER, "
              "ref TEXT, alt TEXT, PRIMARY KEY(rsid,chrom,pos,ref,alt))")
    c.executemany("INSERT INTO snpedia_loci VALUES (?,?,?,?,?)", [
        ("rs1815739", "11", 66328095, "T", "C"),   # canonical SNV -> RECOVERED
        ("rs1815739", "11", 66328095, "T", "A"),   # other co-located ALT (genome lacks)
        ("rs99999",   "5", 500, "C", "T"),         # genome already keys rs99999 -> skip
        ("rs_absent", "9", 900, "A", "G"),         # genome has no variant here -> skip
        ("rs_mismatch","6", 600, "A", "G"),        # genome carries A>C, not A>G -> skip
    ])
    c.commit(); c.close()


class BatchResponseTests(unittest.TestCase):
    def test_incomplete_response_does_not_override_confirmed_no_hit(self):
        results = {"rs1": set(), "rs2": set()}
        answers = [
            {"linksets": [{"ids": [1], "linksetdbs": [{"linkname": "snp_pubmed", "links": [123]}]}]},
            {"linksets": [{"ids": [1]}]},
            {"linksets": []},
        ]
        with patch("rsid_to_pmid.ncbi.get_json", side_effect=answers):
            self.assertEqual(query_dbsnp(list(results), {}, 0, results), ["rs2"])
        self.assertEqual(results, {"rs1": set(), "rs2": set()})


class ColocatedTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="r2p-test-")
        cls.genome = os.path.join(cls.tmp, "genome.db")
        cls.loci = os.path.join(cls.tmp, "snpedia.db")
        _build_genome(cls.genome)
        _build_loci(cls.loci)

    def test_recovers_only_the_colocated_canonical_rsid(self):
        # rs1815739 is carried (T>C at 11:66328095) but keyed rs1857733425 -> recovered.
        # rs99999 (genome keys it), rs_absent (not carried), rs_mismatch (wrong allele)
        # are all excluded; the decoy indel never produces a match.
        self.assertEqual(set(colocated_rsids(self.genome, self.loci)), {"rs1815739"})

    def test_no_loci_table_returns_empty(self):
        empty = os.path.join(self.tmp, "no_loci.db")
        sqlite3.connect(empty).close()
        self.assertEqual(colocated_rsids(self.genome, empty), [])


if __name__ == "__main__":
    unittest.main()
