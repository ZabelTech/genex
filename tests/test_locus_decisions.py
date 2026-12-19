"""Small call-resolution controls. Run with python -m unittest tests.test_locus_decisions."""

import sqlite3
import unittest
from contextlib import closing

from tests.test_variant_identity import CATALOG_SCHEMA
from mcp_server import loci
from mcp_server.call_quality import low_confidence
from mcp_server.genotypes import gt_alleles


class LocusDecisions(unittest.TestCase):
    def setUp(self):
        self.catalog = self.enterContext(closing(sqlite3.connect(":memory:")))
        self.genome = self.enterContext(closing(sqlite3.connect(":memory:")))
        self.genome.row_factory = sqlite3.Row
        self.genome.execute("CREATE TABLE variants(chrom, pos, rsid, ref, alt, gt, dp, gq, filter)")
        self.genome.execute("CREATE TABLE meta(key, value)")
        self.genome.executescript(CATALOG_SCHEMA)

    def place(self, *alleles):
        self.catalog.execute("CREATE TABLE snpedia_loci(rsid, chrom, pos, ref, alt)")
        self.catalog.executemany("INSERT INTO snpedia_loci VALUES ('rs1','1',100,?,?)", alleles)

    def resolve(self, *rows):
        self.genome.execute("DELETE FROM variants")
        self.genome.executemany(
            "INSERT INTO variants(chrom,pos,rsid,ref,alt,gt,dp,gq,filter) "
            "VALUES ('chr1',100,?,?,?,?,?,60,'PASS')", rows)
        ambiguous = set()
        found = loci.resolve_rows(self.catalog, self.genome, {"rs1"},
                                  gt_alleles, low_confidence, ambiguous)
        return {key: (r["rsid"], r["gt"], r["dp"]) for key, r in found.items()}, ambiguous

    def test_missing_locus_table_uses_the_stored_identifier(self):
        carried = ("rs1", "A", "G", "0/1", 30)
        other = ("rs2", "A", "G", "0/1", 30)
        self.assertEqual(self.resolve(carried), ({"rs1": ("rs1", "0/1", 30)}, set()))
        self.assertEqual(self.resolve(other), ({}, set()))

    def test_negative_allele_index_blocks_an_otherwise_valid_call(self):
        # Python negative indexing would falsely corroborate A/G here.
        self.place(("A", "G"))
        for bad in ("0/-1", "0/."):
            self.assertEqual(self.resolve(("rs1", "A", "G", "0/1", 30),
                                          ("rs1", "A", "G", bad, 30)), ({}, {"rs1"}))

    def test_missing_genotype_blocks_a_reference_observation(self):
        self.place(("A", "G"))
        reference = ("rs1", "A", "G", "0/0", 30)
        missing = ("rs1", "A", "G", None, 30)
        self.assertEqual(self.resolve(reference), ({"rs1": ("rs1", "0/0", 30)}, set()))
        self.assertEqual(self.resolve(missing), ({}, {"rs1"}))
        for rows in ((reference, missing), (missing, reference)):
            self.assertEqual(self.resolve(*rows), ({}, {"rs1"}))

    def test_unrelated_reference_row_cannot_supply_a_catalog_call(self):
        self.place(("A", "G"))
        unused = ("rs2", "A", "T", "0/0", 1)
        self.assertEqual(self.resolve(unused), ({}, {"rs1"}))
        # The same SNP can block the placement if its ALT really was called.
        self.assertEqual(self.resolve(("rs2", "A", "T", "0/1", 30)), ({}, {"rs1"}))
        carried = ("rs1", "A", "G", "0/1", 30)
        indel = ("rs2", "A", "AT", "0/1", 30)
        self.assertEqual(self.resolve(unused, carried, indel),
                         ({"rs1": ("rs1", "0/1", 30)}, set()))

    def test_identical_genotypes_keep_the_weakest_evidence_in_both_orders(self):
        self.place(("A", "G"))
        weak = ("rs1", "A", "G", "1|0", 1)
        strong = ("rs1", "A", "G", "0/1", 30)
        for rows in ((weak, strong), (strong, weak)):
            self.assertEqual(self.resolve(*rows), ({"rs1": ("rs1", "1|0", 1)}, set()))

    def test_mixed_reference_bases_are_never_split_siblings(self):
        self.place(("A", "G"), ("C", "T"))
        for first, second in (("0/0", "0/1"), ("0/1", "0/0")):
            self.assertEqual(self.resolve(("rs1", "A", "G", first, 30),
                                          ("rs1", "C", "T", second, 30)), ({}, {"rs1"}))

    def test_reference_conflicts_only_with_the_same_called_alt(self):
        self.place(("A", "G,T"))
        carried = ("rs1", "A", "G", "0/1", 30)
        self.assertEqual(self.resolve(carried, ("rs1", "A", "G", "0/0", 30)), ({}, {"rs1"}))
        self.assertEqual(self.resolve(carried, ("rs1", "A", "T", "0/0", 30)),
                         ({"rs1": ("rs1", "0/1", 30)}, set()))
