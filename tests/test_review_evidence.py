"""Contract checks for missing evidence, lookup identity, and citation harvesting."""
import os
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import chdir, closing
from pathlib import Path
from unittest.mock import patch

import rsid_to_pmid
import webapp
from build_gene_lookup import gene_symbol
from mcp_server import tools
from mcp_server.schemas import ErrorOut
from tests.test_discover import build_world, use, run


class EvidenceReview(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.dict(os.environ, GENOSCOPE_USAGE_LOG="off"))
        self.paths = build_world(self.root)
        self.enterContext(use(self.paths))

    def edit(self, db, sql, args=()):
        with closing(sqlite3.connect(self.paths[db])) as con, con:
            con.execute(sql, args)

    def test_r07_an_unread_site_cannot_satisfy_a_negation(self):
        rule = "and(rs101(A;G),not(rs102(C;T)))"
        self.edit("snpedia", "INSERT INTO genoset_attrs VALUES (?,?,?,?,?)",
                  ("gs9003", 4.0, "Bad", "negation test", rule))

        def hits():
            findings = run(tools.query_findings(limit=100)).findings
            insights = run(tools.discover(lens="risks", limit=25)).insights
            return tuple("gs9003" in {x.id for x in group} for group in (findings, insights))

        self.assertEqual(hits(), (False, False))  # known C/T
        self.edit("genome", "UPDATE variants SET gt='1/1' WHERE rsid='rs102'")
        self.assertEqual(hits(), (True, True))  # known T/T
        self.edit("genome", "UPDATE variants SET gt='./.' WHERE rsid='rs102'")
        self.assertEqual(hits(), (False, False), "no-call was turned into a risk")
        self.edit("genome", "DELETE FROM variants WHERE rsid='rs102'")
        self.assertEqual(hits(), (False, False), "an unobserved genotype became a risk")

    def test_r07_ambiguous_votes_propagate_only_when_they_matter(self):
        # rs1(A) is true, rs1(T) false, rs2(A) unknown. Explicitly test
        # false vs. unknown since either can be nested under another NOT.
        cases = {
            "not(rs2(A))": None,
            "and(rs1(A), rs2(A))": None,
            "and(rs1(T), rs2(A))": False,
            "or(rs1(A), rs2(A))": True,
            "or(rs1(T), rs2(A))": None,
            "atleast(2, rs1(A), rs1(G), rs2(A))": True,
            "atleast(2, rs1(A), rs1(T), rs2(A))": None,
            "atleast(2, rs1(T), rs1(C), rs2(A))": False,
            "not(gs2)": None,  # absent rule
            "not(gs3)": None,  # known rule with missing genotype
            "not(gs4)": None,  # malformed rule
            "not(gs1)": None,  # self-cycle
            "not(gs5)": None,  # indirect cycle
        }
        for rule, expected in cases.items():
            with self.subTest(rule=rule):
                rules = {"gs1": rule, "gs3": "rs2(A)", "gs4": "and(",
                         "gs5": "gs6", "gs6": "gs5"}
                self.assertIs(tools._gs_fires("gs1", {"rs1": ["A", "G"]},
                                             {}, rules, {}, set()), expected)

    def test_r07_rule_and_direct_lookups_agree_on_aliases(self):
        shown = run(tools.query_findings(rsid="rs1815739")).findings[0]
        self.assertIn("C;T", shown.genotype)
        for key, rule in (("gs9001", "rs1815739(C;T)"), ("gs9002", "not(rs1815739(C;T))")):
            self.edit("snpedia", "INSERT INTO genoset_attrs VALUES (?,?,?,?,?)",
                      (key, 4.0, "Bad", "alias test", rule))
        found = {x.id for x in run(tools.query_findings(limit=100)).findings}
        self.assertEqual(found & {"gs9001", "gs9002"}, {"gs9001"})
        # A conflicting observation cannot turn the negation into a match either.
        self.edit("genome", """INSERT INTO variants (chrom,pos,rsid,ref,alt,gt)
                  VALUES ('11',66328095,'rs1815739','T','C','1/1')""")
        found = {x.id for x in run(tools.query_findings(limit=100)).findings}
        self.assertFalse(found & {"gs9001", "gs9002"})

    def test_r13_each_gene_in_a_composite_is_searchable(self):
        combined = gene_symbol("LOC100996442:100996442|BRCA1:672")
        self.edit("snpedia", "UPDATE gene_lookup SET gene=? WHERE rsid='rs101'", (combined,))
        self.assertEqual(run(tools.query_findings(rsid="rs101")).findings[0].gene, combined)
        for symbol in ("LOC100996442", "BRCA1", "BRCA", "RCA1", combined):
            with self.subTest(symbol=symbol):
                ids = [f.id for f in run(tools.query_findings(gene=symbol)).findings]
                self.assertEqual(ids.count("rs101"), int(symbol not in ("BRCA", "RCA1")))

    def test_r14_upload_harvests_canonical_publications(self):
        # Run the actual local PMID join with the arguments selected by the web worker.
        index = self.root / "mapping.db"
        with closing(sqlite3.connect(index)) as con, con:
            con.executescript("""CREATE TABLE rsid2pmid(rsid TEXT,pmid TEXT);
                INSERT INTO rsid2pmid VALUES ('rs1815739','1004'), ('rs101','1001'),
                    ('rs9999','9999');""")
        self.edit("snpedia", "INSERT INTO snpedia_loci VALUES ('rs9999','11',66328095,'T','A')")
        # Omit the synthetic PRS and ancestry marker IDs from this CLI input.
        self.edit("genome", "DELETE FROM variants WHERE rsid NOT IN ('rs101','rs1857733425')")
        shutil.copyfile(self.paths["genome"], self.root / "result.sqlite")
        self.enterContext(patch.object(webapp, "LITVAR_DB", self.root / "absent"))
        self.enterContext(patch.object(webapp, "SNPEDIA_DB", index))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(chdir(self.root))

        def offline(job, phase, log_path, job_dir, log, script, *args):
            if phase != "pmids":
                return "skipped"
            self.assertIn("--snpedia-db", args)  # local only
            self.assertEqual(rsid_to_pmid.main(list(args)), 0)
            return "done"

        def corpus():
            return {tuple(row.split("\t")[:2]) for row in Path("pmids.tsv").read_text().splitlines()}

        with patch.object(webapp, "_safe_step", side_effect=offline):
            webapp._run_literature("demo", self.root, self.root / "log", lambda *_: None, 2)
        actual = corpus()
        self.assertIn(("rs101", "1001"), actual)
        self.assertEqual(rsid_to_pmid.main(["--from-sqlite", "result.sqlite",
                          "--snpedia-db", str(index), "--loci-db", self.paths["snpedia"],
                          "-o", "pmids.tsv"]), 0)
        self.assertIn(("rs1815739", "1004"), corpus())
        self.assertIn(("rs1815739", "1004"), actual)
        self.assertNotIn(("rs9999", "9999"), actual, "same locus but wrong allele")

    def test_r14_mixed_chromosome_names_keep_allele_checks(self):
        self.edit("genome", "UPDATE variants SET chrom='chr11' WHERE rsid='rs1857733425'")
        self.edit("genome", """INSERT INTO variants (chrom,pos,rsid,ref,alt,gt)
                  VALUES ('MT',870,'rs911','C','A','1')""")
        self.edit("snpedia", """INSERT INTO snpedia_loci VALUES
                  ('rs912','chrM',870,'C','A'),
                  ('rs913','chrMT',870,'C','G'),
                  ('rs914','M',870,'T','A'),
                  ('rs915','chr1',1010,'A','G'),
                  ('rs916','chr1',1010,'A','GA')""")
        matches = rsid_to_pmid.colocated_rsids(self.paths["genome"], self.paths["snpedia"])
        self.assertCountEqual(matches, ["rs1815739", "rs912", "rs915"])

    def test_r14_lookup_without_stored_ids_depends_on_actual_locus_match(self):
        self.edit("genome", "UPDATE variants SET rsid=NULL")
        self.edit("snpedia", "CREATE TABLE rsid2pmid(rsid TEXT, pmid TEXT)")
        self.edit("snpedia", "INSERT INTO rsid2pmid VALUES ('rs1815739', '1004')")
        outfile = self.root / "no_ids.tsv"
        args = ["--from-sqlite", self.paths["genome"], "--loci-db", self.paths["snpedia"],
                "--snpedia-db", self.paths["snpedia"], "-o", str(outfile)]
        self.assertEqual(rsid_to_pmid.main(args), 0)
        self.assertIn("rs1815739\t1004\tsnpedia", outfile.read_text().splitlines())
        self.edit("snpedia", "UPDATE snpedia_loci SET alt='A' WHERE rsid='rs1815739'")
        self.assertEqual(rsid_to_pmid.main(args), 2)

    def test_r18_supported_rsids_still_resolve(self):
        for value in ("rs101", "  RS101 ", "101", "rs00101"):
            with self.subTest(value=value):
                self.assertEqual(run(tools.query_variant(rsid=value)).variants[0].rsid, "rs101")
                self.assertEqual(run(tools.query_findings(rsid=value)).findings[0].id, "rs101")

    def test_r18_another_identifier_must_not_resolve_to_an_rsid(self):
        for value in ("gs101", "chr1:101", "PGS000101", "rs100;rs101", "rs101x", "", "  "):
            for fn in (tools.query_variant, tools.query_findings):
                with self.subTest(value=value, fn=fn.__name__):
                    out = run(fn(rsid=value))
                    self.assertIsInstance(out, ErrorOut, f"{value} resolved as rs101")
                    self.assertIn("invalid rsid", out.message)
                    self.assertIn("genoset=", out.suggestion)
                    self.assertIn("chrom=", out.suggestion)


if __name__ == "__main__":
    unittest.main()
