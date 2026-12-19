"""Regression tests for split records, mitochondrial coverage and rsID aliases.

Run from the genex root with python -m unittest tests.test_review_loci.
All inputs are synthetic. Frequency values are arbitrary test data.
"""

import asyncio
import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from itertools import permutations
from pathlib import Path
from unittest.mock import patch

from tests.test_variant_identity import CATALOG_SCHEMA
from tests.interface_contract import next_args
from mcp_server import genome_context, genotype_calls
from mcp_server.schemas import ErrorOut
from tests import stamp_coverage


class LocusTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        sources = ("GENOME_DB", "SNPEDIA_DB", "PUBMED_DB", "PRS_DB", "PRS_PERF_DB",
                   "CLINVAR_DB", "FINER_ANCESTRY_DB", "GWAS_DB", "FULLTEXT_MANIFEST")
        paths = {key: str(root / f"{key}.sqlite") for key in sources}
        self.enterContext(patch.dict(os.environ, paths, GENOSCOPE_USAGE_LOG="off",
                                    GENOSCOPE_MAX_RESPONSE_CHARS="100000"))
        from mcp_server import lineage, tools
        self.tools = tools
        self.lineage = lineage
        self.genome = self.enterContext(closing(sqlite3.connect(paths["GENOME_DB"])))
        self.ref = self.enterContext(closing(sqlite3.connect(paths["SNPEDIA_DB"])))
        self.genome.executescript("""
            CREATE TABLE meta(key TEXT PRIMARY KEY, value TEXT);
            INSERT INTO meta VALUES ('build', 'GRCh37');
            CREATE TABLE variants(id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
                rsid TEXT, ref TEXT, alt TEXT, gt TEXT, qual REAL DEFAULT 60,
                filter TEXT DEFAULT 'PASS', dp INTEGER DEFAULT 40, gq INTEGER DEFAULT 99,
                info TEXT);
            CREATE INDEX idx_rsid ON variants(rsid);
            CREATE INDEX idx_pos ON variants(chrom, pos);
        """)
        self.genome.executescript(CATALOG_SCHEMA)
        self.ref.executescript("""
            CREATE TABLE genotype_attrs(rsid, allele1, allele2, magnitude, repute,
                                        summary, orientation);
            CREATE TABLE snpedia_loci(rsid, chrom, pos, ref, alt);
            CREATE TABLE pop_freq(rsid, population, genotype, freq);
            INSERT INTO genotype_attrs VALUES
              ('rs53576','G','G',2.5,'Good','G/G test','plus'),
              ('rs53576','A','A',2.8,'Bad','A/A test','plus'),
              ('rs1815739','C','C',2.2,'Good','alias test','plus');
            INSERT INTO snpedia_loci VALUES ('rs1815739','11',66328095,'T','C');
            INSERT INTO pop_freq VALUES ('rs1815739','EUR','C;C',0.61);
        """)

    def set_split_rows(self, rows):
        with self.genome as db:
            db.execute("DELETE FROM variants WHERE rsid='rs53576'")
            db.executemany("""INSERT INTO variants(chrom,pos,rsid,ref,alt,gt)
                              VALUES ('3',8762685,'rs53576','A',?,?)""", rows)

    def findings(self, rsid):
        out = asyncio.run(self.tools.query_findings(rsid=rsid, population="EUR"))
        return [(f.genotype, f.population_geno_freq, f.frequency_flag) for f in out.findings]

    def lookup_placements(self, sites):
        with self.ref as db:
            db.execute("DELETE FROM snpedia_loci WHERE rsid='rs99'")
            db.executemany("INSERT INTO snpedia_loci VALUES ('rs99',?,?,?,?)", sites)
        return asyncio.run(self.tools.query_variant(rsid="rs99"))

    def test_trait_and_findings_resolve_the_same_observation(self):
        """Only an absent site may use coverage, even when both calls pass QC."""
        self.genome.row_factory = sqlite3.Row
        self.genome.executescript("""
            CREATE TABLE callable_regions(chrom, start, end, status, mean_dp);
            INSERT INTO callable_regions VALUES ('chr1',100,100,'callable',30);
        """)
        with self.genome as db:
            stamp_coverage(db)
        with self.ref as db:
            db.execute("INSERT INTO snpedia_loci VALUES ('rs2','1',100,'G','T')")
            db.executemany("INSERT INTO genotype_attrs VALUES "
                           "('rs2',?,?,2.5,'Good','test','plus')",
                           [("G", "G"), ("G", "T"), ("T", "T")])
        trait = {"id": "test", "snp": {"rsid": "rs2", "chrom": "1", "pos": 100,
                                       "ref": "G", "alt": "T"}}
        ctx = genome_context.GenotypeContext()
        missing = genome_context.determine_genotype(self.genome, trait, ctx)
        self.assertEqual((missing.genotype, missing.confirmed), ("(G;G)", True))
        observed = ("1", "T", "0/1")
        cases = [
            (("1", "T", "0/0"), None, "conflicting_rows"),
            (("ChR1", "t", "0|0"), None, "conflicting_rows"),
            (("chr1", "T", "1/1"), None, "conflicting_rows"),
            (("chr1", "A", "0/1"), None, "unexpected_allele"),
            (("chr1", "T", "1|0"), "(G;T)", None),
            (("chr1", "A", "0/0"), "(G;T)", None),
        ]
        for symbol in (".", "<NON_REF>", "<*>"):
            cases.extend([(("1", symbol, "0/0"), "(G;T)", None),
                          (("1", symbol, "0/1"), None, "unexpected_allele")])
        for sibling, expected, reason in cases:
            for order in permutations([observed, sibling]):
                with self.genome as db:
                    db.execute("DELETE FROM variants")
                    db.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,gt,dp,gq) "
                                   "VALUES (?,100,'rs2','G',?,?,30,40)", order)
                with self.subTest(order=order, consumer="trait"):
                    call = genome_context.determine_genotype(self.genome, trait, ctx)
                    self.assertEqual((call.genotype, call.reason), (expected, reason))
                    self.assertFalse(call.confirmed or call.assumed)
                with self.subTest(order=order, consumer="findings"):
                    findings = self.findings("rs2")
                    self.assertEqual([g for g, _, _ in findings], [expected] if expected else [])
                    ambiguous = set()
                    genotype_calls.resolved_genotypes({"rs2"}, ambiguous=ambiguous)
                    self.assertEqual(ambiguous, set() if expected else {"rs2"})

    def test_multiple_placements_cannot_select_a_reference_by_coverage(self):
        self.genome.executescript("""
            CREATE TABLE callable_regions(chrom, start, end, status, mean_dp);
            INSERT INTO callable_regions VALUES
                ('chr1',11,20,'callable',30), ('1',25,25,'filtered',NULL),
                ('1',30,40,'callable',24), ('2',11,20,'no_coverage',0);
            INSERT INTO variants(chrom,pos,rsid,ref,alt,gt,filter) VALUES
                ('chr1',100,'rs10','A','T','0/1','PASS'),
                ('1',101,'rs11','A','T','0/1','LowQual');
        """)
        for source in ("provided", "estimated"):
            with self.genome as db:
                stamp_coverage(db, source)
            for chrom, pos in (("2", 15), ("1", 21), ("1", 25), ("1", 30),
                               ("1", 100), ("chr1", 101)):
                sites = [("1", 15, "A", "C"), ("CHR1", 15, "A", "C"), (chrom, pos, "A", "C")]
                for order in permutations(sites):
                    with self.subTest(source=source, order=order):
                        result = self.lookup_placements(order)
                        self.assertIsInstance(result, ErrorOut)
                        self.assertEqual((result.error_type, result.entity),
                                         ("insufficient_evidence", "variant"))
                        self.assertIn("chrom", result.suggestion)
                        self.assertIn("pos", result.suggestion)

    def test_one_placement_aliases_share_coverage_but_cannot_hide_a_call(self):
        self.genome.executescript("""
            CREATE TABLE callable_regions(chrom, start, end, status, mean_dp);
            INSERT INTO callable_regions VALUES ('chrM',1,20,'callable',30);
        """)
        sites = [("MT", 15, "A", "G"), ("chrm", 15, "A", "G"), ("MT", 15, "A", "G")]
        for source, status in (("estimated", "estimated_coverage"), ("provided", "homozygous_reference")):
            with self.genome as db:
                stamp_coverage(db, source)
            result = self.lookup_placements(sites)
            self.assertEqual((result.status, result.region_mean_dp), (status, 30))
        with self.genome as db:
            db.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,gt,filter) "
                       "VALUES ('ChrMt',15,'rs10','A','T','0/1','LowQual')")
        result = self.lookup_placements(sites)
        self.assertIsInstance(result, ErrorOut)
        self.assertEqual(result.error_type, "not_found")

    def test_raw_matches_across_placements_preserve_every_compatible_record(self):
        self.genome.executescript("""
            INSERT INTO variants(chrom,pos,rsid,ref,alt,gt,filter) VALUES
                ('chr1',15,'rs10','A','C','0/1','PASS'),
                ('chr1',15,'rs10','A','T','0/1','LowQual'),
                ('chr1',15,'rs11','A','AT','1/1','PASS'),
                ('2',15,'rs10','A','G','0/1','PASS');
        """)
        sites = [("1", 15, "A", "C,T"), ("chr1", 15, "A", "T"), ("chr2", 15, "A", "G")]
        direct = asyncio.run(self.tools.query_variant(rsid="rs10"))
        self.assertEqual([(v.chrom, v.alt) for v in direct.variants],
                         [("chr1", "C"), ("2", "G"), ("chr1", "T")])
        for order in permutations(sites):
            with self.subTest(order=order):
                result = self.lookup_placements(order)
                self.assertEqual(result.total_matches, 3)
                self.assertEqual(result.variants, direct.variants)

    def test_r04_split_findings(self):
        """A split-off unused ALT must not introduce a second genotype or change rarity."""
        with self.ref as db:
            db.executemany("INSERT INTO pop_freq VALUES('rs53576','EUR',?,?)",
                           [("G;G", 0.62), ("A;A", 0.001)])
        called, sibling = ("G", "1/1"), ("T", "0/0")
        for rows in ([called], [called, sibling], [sibling, called]):
            self.set_split_rows(rows)
            with self.subTest(rows=rows):
                self.assertEqual(self.findings("rs53576"), [("(G;G)", 0.62, None)])

    def test_r04_split_ancestry(self):
        """A split sibling must not change the estimate or genome summary."""
        # Reach the 20-marker minimum with 19 neutral sites and one informative site.
        neutral = [f"rs{1000000+i}" for i in range(19)]
        with self.genome as db:
            db.executemany("""INSERT INTO variants(chrom,pos,rsid,ref,alt,gt)
                              VALUES ('5',?,?,'A','G','0/1')""", list(enumerate(neutral, 1000)))
        with self.ref as db:
            for pop in ("AFR", "AMR", "EAS", "EUR", "SAS"):
                gg = {"EUR": 0.62, "AFR": 0.001}.get(pop, 0.05)
                aa = {"AFR": 0.62, "EUR": 0.001}.get(pop, 0.05)
                db.executemany("INSERT INTO pop_freq VALUES('rs53576',?,?,?)",
                               [(pop, "G;G", gg), (pop, "A;A", aa), (pop, "A;G", 1-gg-aa)])
                db.executemany("INSERT INTO pop_freq VALUES(?,?,?,?)",
                               [(rs, pop, gt, freq) for rs in neutral
                                for gt, freq in (("A;G", 0.5), ("G;G", 0.25), ("A;A", 0.25))])
        called, sibling = ("G", "1/1"), ("T", "0/0")
        for rows in ([called], [called, sibling], [sibling, called]):
            self.set_split_rows(rows)
            ancestry = asyncio.run(self.tools.infer_ancestry())
            summary = asyncio.run(self.tools.genome_summary()).annotation
            with self.subTest(rows=rows):
                self.assertEqual((ancestry.superpopulation, ancestry.markers_used,
                                  summary.ancestry.superpopulation, summary.snpedia.genotypes_carried),
                                 ("EUR", 20, "EUR", 1))

    def test_r04_split_conflicts_are_withheld(self):
        """A second called SNP can invalidate the apparent ref/ALT pair even if
        only one allele and one identifier are known to the catalog.
        """
        with self.ref as db:
            db.execute("INSERT INTO genotype_attrs VALUES "
                       "('rs53576','A','G',2.5,'Good','A/G test','plus')")
        for placed in (False, True):
            if placed:
                with self.ref as db:
                    db.execute("INSERT INTO snpedia_loci VALUES "
                               "('rs53576','chr3',8762685,'A','G')")
            for other, gt in [("T", "0/1"), ("G", "0/0"), ("G", "1/1")]:
                self.set_split_rows([("G", "0/1")])
                with self.genome as db:
                    db.execute("""INSERT INTO variants(chrom,pos,rsid,ref,alt,gt)
                                  VALUES ('3',8762685,'rs999','A',?,?)""", (other, gt))
                with self.subTest(placed=placed, alt=other, gt=gt):
                    out = asyncio.run(self.tools.query_findings(rsid="rs53576"))
                    self.assertEqual(out.findings, [])
                    self.assertIn("unambiguous", out.suggestion)
                    self.assertEqual(genotype_calls.user_plus_genotypes({"rs53576"}), {})

    def test_r04_split_identical_calls_and_unrelated_indel(self):
        """Do not throw out a reproducible SNP because a different indel shares its anchor."""
        self.set_split_rows([("G", "1/1"), ("G", "1|1")])
        with self.genome as db:
            db.execute("""INSERT INTO variants(chrom,pos,rsid,ref,alt,gt)
                          VALUES ('3',8762685,'rs999','A','AG','0/1')""")
            db.execute("UPDATE variants SET gq=80 WHERE gt='1/1'")
            db.execute("UPDATE variants SET dp=1 WHERE gt='1|1'")
        self.assertEqual(self.findings("rs53576"), [("(G;G)", None, None)])
        out = asyncio.run(self.tools.query_findings(rsid="rs53576"))
        self.assertTrue(out.findings[0].call.low_confidence)

    def test_r09_mt_confidence(self):
        """Only useful chrM coverage can lift the confidence cap for a sparse sample."""
        # The same seven synthetic H1 calls as the repository's maternal control.
        profile = [(263, "A", "G"), (750, "A", "G"), (1438, "A", "G"), (3010, "G", "A"),
                   (4769, "A", "G"), (8860, "A", "G"), (15326, "A", "G")]
        with self.genome as db:
            db.executemany("""INSERT INTO variants(chrom,pos,ref,alt,gt)
                              VALUES ('chrM',?,?,?,'1/1')""", profile)
        for track, expected in [(None, "low"), ([], "low"), ([("1", 1, 5, "callable")], "low"),
                                ([("chrM", 1, 16569, "no_coverage")], "low"),
                                ([("chrM", 1, 263, "callable")], "low"),
                                ([("MT", 1, 9999, "callable"),
                                  ("chrM", 10000, 16569, "callable")], "high"),
                                ([("chrM", 1, 16569, "callable")], "high")]:
            with self.genome as db:
                db.execute("DROP TABLE IF EXISTS callable_regions")
                db.execute("DROP TABLE IF EXISTS callable_regions_meta")
                if track is not None:
                    db.execute("CREATE TABLE callable_regions(chrom, start, end, status, mean_dp)")
                    db.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,NULL)", track)
                    stamp_coverage(db)
            with self.subTest(track=track):
                result = asyncio.run(self.lineage.lineage(population="EUR")).maternal
                self.assertEqual((result.haplogroup, result.confidence), ("H1", expected))
        # Full-length interpolation still doesn't measure the missing markers.
        with self.genome as db:
            stamp_coverage(db, source="estimated")
        result = asyncio.run(self.lineage.lineage(population="EUR")).maternal
        self.assertEqual(result.confidence, "low")

    def test_r15_alias_frequency(self):
        """A positional match must use its actual genotype and the catalog's rsID."""
        with self.genome as db:
            db.execute("""INSERT INTO variants(chrom,pos,rsid,ref,alt,gt)
                          VALUES ('11',66328095,'rs1857733425','T','C','1/1')""")
        self.assertEqual(self.findings("rs1815739"), [("(C;C)", 0.61, None)])
        self.set_split_rows([("G", "1/1")])
        first = asyncio.run(self.tools.query_findings(limit=1, population="EUR", clump=True))
        page = asyncio.run(self.tools.query_findings(**next_args(first)))
        self.assertEqual([(f.id, f.population_geno_freq) for f in page.findings],
                         [("rs1815739", 0.61)])


if __name__ == "__main__":
    unittest.main()
