"""Shared call operations on synthetic genome and catalog records."""

import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from mcp_server.call_quality import low_confidence
from mcp_server.coverage import callable_status
from mcp_server.genotype_calls import (
    PLACEHOLDER_ALTS, alleles_match, plus_genotype, resolved_genotypes, row_frequencies,
    user_plus_genotypes,
)
from tests import stamp_coverage


class GenotypeCalls(unittest.TestCase):
    def test_only_known_minus_strand_base_pairs_are_complemented(self):
        self.assertTrue(alleles_match(["a", "G"], "c", "T", "minus"))
        self.assertTrue(alleles_match(["A", "AT"], "AT", "A", "minus"))
        self.assertFalse(alleles_match(["A", "A"], "T", "T", "plus"))
        self.assertFalse(alleles_match(["A", "A"], "T", "T", None))
        self.assertTrue(alleles_match(["A", "A"], "T", "T", "minus"))

    def test_one_copy_matches_its_own_page_and_two_equal_alleles(self):
        # SNPedia lists a man's allele on chrX as Rs6152(A). Many X pages have only (A;A).
        for missing in (None, ""):
            self.assertTrue(alleles_match(["a"], "A", missing, "plus"))
            self.assertTrue(alleles_match(["T"], "A", missing, "minus"))
            self.assertFalse(alleles_match(["A", "A"], "A", missing, "plus"))
            self.assertFalse(alleles_match(["A"], missing, missing, "plus"))
        self.assertTrue(alleles_match(["T"], "A", "A", "minus"))
        self.assertFalse(alleles_match(["A"], "A", "G", "plus"))

    def test_plus_genotype_decodes_indices_before_sorting(self):
        self.assertEqual(plus_genotype({"gt": "1|2", "ref": "C", "alt": "t,a"}), "A;T")
        self.assertEqual(plus_genotype({"gt": "0/0", "ref": "C", "alt": None}), "C;C")
        self.assertIsNone(plus_genotype({"gt": "./.", "ref": "C", "alt": "T"}))
        self.assertIsNone(plus_genotype({"gt": "0/-1", "ref": "C", "alt": "T"}))
        self.assertIsNone(plus_genotype({"gt": "1", "ref": "C", "alt": "T"}))

    def test_missing_counts_differ_from_low_or_malformed_counts(self):
        self.assertFalse(low_confidence(None, None, None))
        self.assertFalse(low_confidence(10, 20, "PASS"))
        for dp, gq in [(0, None), (None, 0), (9, 20), (10, 19), ("10", 20), (10, 20.0)]:
            with self.subTest(dp=dp, gq=gq):
                self.assertTrue(low_confidence(dp, gq, "PASS"))
        self.assertTrue(low_confidence(10, 20, "LowQual"))

    def test_empty_request_needs_no_databases(self):
        with tempfile.TemporaryDirectory() as root, patch.dict(
                os.environ, SNPEDIA_DB=str(Path(root) / "missing")):
            self.assertEqual(resolved_genotypes(set()), {})

    def test_catalog_alias_conflict_and_missing_marker(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        with closing(sqlite3.connect(root / "catalog")) as sn:
            sn.executescript("""
                CREATE TABLE snpedia_loci(rsid,chrom,pos,ref,alt);
                INSERT INTO snpedia_loci VALUES ('rs1','1',1,'T','A'), ('rs2','1',2,'T','A');
            """)
        with closing(sqlite3.connect(root / "genome")) as gn:
            gn.executescript("""
                CREATE TABLE meta(key,value);
                INSERT INTO meta VALUES ('build', 'GRCh37');
                CREATE TABLE variants(id,chrom,pos,rsid,ref,alt,gt,dp,gq,filter,qual,info);
                INSERT INTO variants(chrom,pos,rsid,ref,alt,gt) VALUES
                    ('chr1',1,'rs9','t','a','0|1'),
                    ('chr1',2,'rs2','T','A','0/1'),
                    ('chr1',2,'rs2','T','A','0/0');
            """)
        with patch.dict(os.environ, GENOME_DB=str(root / "genome"), SNPEDIA_DB=str(root / "catalog")):
            markers = {"rs1", "rs2", "rs3"}
            ambiguous = {"rs0"}
            calls = resolved_genotypes(markers, ambiguous=ambiguous)
            self.assertEqual({key: row["rsid"] for key, row in calls.items()}, {"rs1": None})
            self.assertEqual(ambiguous, {"rs0", "rs2"})
            self.assertEqual(user_plus_genotypes(markers), {"rs1": "A;T"})

    def test_frequency_keys_keep_alleles_and_errors_affect_all_rows(self):
        db = self.enterContext(closing(sqlite3.connect(":memory:")))
        db.row_factory = sqlite3.Row
        db.executescript("""
            CREATE TABLE variants(id,chrom,pos,ref,alt);
            INSERT INTO variants VALUES (1,'chr1',2,'A','G'), (2,'chr1',2,'A','T');
        """)
        rows = db.execute("SELECT * FROM variants ORDER BY id").fetchall()
        rows[1] = dict(rows[1])
        first, second = ("chr1", 2, "A", "G"), ("chr1", 2, "A", "T")
        self.assertEqual(row_frequencies(db, rows)[first]["status"], "not_built")
        db.executescript("""
            CREATE TABLE meta(key,value);
            INSERT INTO meta VALUES ('variant_freq_contigs','["1"]'), ('variant_freq_samples','50'),
                ('variant_freq_source','fixture'), ('variant_freq_built_at','today');
            CREATE TABLE variant_freq(variant_id,ac,an,af,afr_af,amr_af,eas_af,eur_af,sas_af);
            INSERT INTO variant_freq(variant_id,ac,an,af) VALUES (1,25,100,0.25);
        """)
        result = row_frequencies(db, rows)
        self.assertEqual(result[first]["af"], 0.25)
        self.assertEqual(result[second]["status"], "not_seen")
        # The second lookup alone reaches the malformed rejection table.
        db.execute("CREATE TABLE variant_freq_rejected(wrong_column)")
        failed = row_frequencies(db, rows)
        self.assertEqual({key: value["status"] for key, value in failed.items()},
                         {first: "not_built", second: "not_built"})
        self.assertEqual(failed[first]["note"], "allele frequencies could not be read for this genome")

    def test_coverage_aliases_gaps_filters_and_source(self):
        db = self.enterContext(closing(sqlite3.connect(":memory:")))
        self.assertIsNone(callable_status(db, [("MT", 3)]))
        db.executescript("""
            CREATE TABLE callable_regions(chrom,start,end,status,mean_dp);
            INSERT INTO callable_regions VALUES ('chrM',1,3,'callable',18),
                ('chrM',5,5,'filtered',30), ('chrM',6,7,'no_coverage',0);
        """)
        stamp_coverage(db)
        self.assertEqual(callable_status(db, [("MT", 3)]), ("homozygous_reference", 18))
        self.assertIsNone(callable_status(db, [("M", 4)]))
        self.assertEqual(callable_status(db, [("M", 5)]), ("filtered", None))
        self.assertEqual(callable_status(db, [("M", 6)]), ("no_coverage", 0))
        for source, status in (("provided", "homozygous_reference"), ("estimated", "estimated_coverage")):
            stamp_coverage(db, source)
            self.assertEqual(callable_status(db, [("M", 3), ("chrMT", 3)]), (status, 18))
            for other in (4, 5, 6):
                sites = [("M", other), ("MT", 3)]
                self.assertIsNone(callable_status(db, sites))
                self.assertIsNone(callable_status(db, reversed(sites)))

    def test_spanning_deletion_is_not_a_reference_placeholder(self):
        self.assertEqual(PLACEHOLDER_ALTS, {".", "<NON_REF>", "<*>"})
