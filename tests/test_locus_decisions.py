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

    def test_two_called_alts_of_one_record_are_one_genotype(self):
        # bcftools norm splits 1/2 into 1/0 and 0/1. The person carries both ALTs and
        # no reference base, so dropping the site hides what was read best.
        self.place(("A", "G,T,C"))
        first, second = ("rs1", "A", "G", "1/0", 30), ("rs1", "A", "T", "0/1", 12)
        unused = ("rs1", "A", "C", "0/0", 30)
        for rows in ((first, second), (second, first), (unused, second, first)):
            with self.subTest(rows=rows):
                self.assertEqual(self.resolve(*rows), ({"rs1": ("rs1", "1/2", 12)}, set()))
                call, = loci.resolve_rows(self.catalog, self.genome, {"rs1"}, gt_alleles,
                                          low_confidence).values()
                self.assertEqual(gt_alleles(call["gt"], call["ref"], call["alt"]), ["G", "T"])
        phased = ("rs1", "A", "G", "0|1", 30), ("rs1", "A", "T", "1|0", 30)
        self.assertEqual(self.resolve(*phased)[0], {"rs1": ("rs1", "1/2", 30)})

    def test_only_complementary_copies_are_joined(self):
        self.place(("A", "G,T"), ("C", "T"))
        first, second = ("rs1", "A", "G", "1/0", 30), ("rs1", "A", "T", "0/1", 30)
        for rows in ((("rs1", "A", "G", "0/1", 30), second),        # both name one copy
                     (("rs1", "A", "G", "1/1", 30), second),        # three ALT copies
                     (("rs1", "A", "G", "1/1", 30), ("rs1", "A", "G", "0/1", 30)),
                     (("rs1", "A", "G", "1/1", 30), ("rs1", "A", "G", "0/0", 30)),
                     (first, second, ("rs1", "A", "G", "0/0", 30)),
                     (first, ("rs1", "A", "C", "0/1", 30)),         # unknown to the catalog
                     (first, ("rs1", "C", "T", "0/1", 30))):        # another reference base
            with self.subTest(rows=rows):
                self.assertEqual(self.resolve(*rows), ({}, {"rs1"}))

    def test_one_allele_is_complete_only_where_one_copy_is_normal(self):
        # Callers may write a man's X as `1`. On an autosome the second copy is missing.
        self.catalog.execute("CREATE TABLE snpedia_loci(rsid, chrom, pos, ref, alt)")
        for chrom, pos, complete in (("X", 2699520, False), ("X", 2699521, True),
                                     ("X", 154931043, True), ("X", 154931044, False),
                                     ("Y", 2649520, False), ("Y", 2649521, True),
                                     ("MT", 100, True), ("1", 100, False)):
            self.catalog.execute("DELETE FROM snpedia_loci")
            self.catalog.execute("INSERT INTO snpedia_loci VALUES ('rs1',?,?,'A','G,T')",
                                 (chrom, pos))
            for rows in ([("G", "1")], [("G", "1"), ("T", "0")]):
                self.genome.execute("DELETE FROM variants")
                self.genome.executemany(
                    "INSERT INTO variants(chrom,pos,rsid,ref,alt,gt,dp,gq,filter) "
                    "VALUES (?,?,'rs1','A',?,?,30,60,'PASS')",
                    [("chrM" if chrom == "MT" else f"chr{chrom}", pos, *row) for row in rows])
                ambiguous = set()
                found = loci.resolve_rows(self.catalog, self.genome, {"rs1"},
                                          gt_alleles, low_confidence, ambiguous)
                with self.subTest(chrom=chrom, pos=pos, rows=rows):
                    self.assertEqual([r["gt"] for r in found.values()], ["1"] * complete)
                    self.assertEqual(ambiguous, set() if complete else {"rs1"})
