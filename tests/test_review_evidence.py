"""Contract checks for missing evidence, lookup identity, and citation harvesting."""
import io
import json
import os
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import chdir, closing, redirect_stderr
from pathlib import Path
from unittest.mock import patch

import build_ld_blocks
import build_mesh
import build_pop_freq
import build_pubtypes
import build_search_index
import build_snpedia_db
import pmid_metadata
import rsid_to_pmid
import webapp
from build_gene_lookup import gene_symbol
from mcp_server import findings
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

    def test_incomplete_or_malformed_criteria_cannot_fire(self):
        for rule in ("rs101(A;G) and rs101(C;C)", "rs101(A;G),rs101(C;C)",
                     "not(rs101())", "not(rs101(A;))", "not(rs101(A;G;T))",
                     "not(rs101(A/G))", "atleast(1rs101(G))", "and()", "not(rs101(G),rs101(A))"):
            with self.subTest(rule=rule):
                rules = {"gs1": rule, "gs2": "not(gs1)"}
                for gs in rules:
                    self.assertIsNone(findings._gs_fires(gs, {"rs101": ["A", "G"]},
                                                      {}, rules, {}, set()))

    def test_genoset_only_page_needs_no_single_site_frequencies(self):
        page = run(tools.query_findings(genoset="gs1", population="EUR"))
        self.assertEqual([(f.id, f.type) for f in page.findings], [("gs1", "genoset")])

    def test_public_repute_case_matches_both_genotypes_and_genosets(self):
        for value, variant, rule in (("Good", "rs101", "gs1"), ("Bad", "rs102", "gs3")):
            expected = run(tools.query_findings(repute=value))
            self.assertTrue({variant, rule} <= {f.id for f in expected.findings})
            for label in (value.lower(), value.upper(), value.swapcase()):
                with self.subTest(repute=label):
                    page = run(tools.query_findings(repute=label))
                    self.assertEqual(page.findings, expected.findings)
        self.assertEqual(run(tools.query_findings(repute="goodish")).total_matches, 0)

    def test_clumps_respect_chromosome_aliases_and_local_block_ids(self):
        # Chromosome 6 already has a block numbered 1. Its members have
        # different genes, so a failed chromosome match drops the grouping.
        self.edit("snpedia", "INSERT INTO ld_blocks VALUES ('1',1009,1012,1,'EUR')")
        for label in ("6", "chr6"):
            with self.subTest(label=label):
                self.edit("genome", "UPDATE variants SET chrom=? WHERE chrom='6'", (label,))
                page = run(tools.query_findings(clump=True, limit=100))
                leads = {f.id: f for f in page.findings}
                self.assertIn("rs101", leads)
                self.assertEqual(leads["rs203"].clump_members, ["rs201", "rs202"])
                lens = run(tools.discover(lens="good_news", min_evidence="D", limit=25))
                shown = {i.id: i for i in lens.insights}
                self.assertIn("rs101", shown)
                self.assertEqual([shown[rs].clump_size for rs in ("rs201", "rs202", "rs203")
                                  if rs in shown], [3])

    def test_population_specific_ld_selection_including_inferred_population(self):
        # EUR groups all three. The first two share one block in the AFR map.
        self.edit("snpedia", """INSERT INTO ld_blocks VALUES
                  ('chr6',31000000,32600000,1,'AFR'), ('6',32600001,33500000,2,'AFR')""")
        for pop, expected in [(None, ["rs203"]), ("afr", ["rs203", "rs202"])]:
            page = run(tools.query_findings(chrom="6", clump=True, population=pop))
            self.assertTrue(page.clumped)
            self.assertEqual([f.id for f in page.findings], expected)
        self.edit("snpedia", """UPDATE pop_freq SET freq=CASE population
                  WHEN 'AFR' THEN 0.6 ELSE 0.05 END WHERE rsid LIKE 'rs880%'""")
        for pop, expected in [(None, {"rs201": 2, "rs203": 1}),
                              ("AFR", {"rs201": 2, "rs203": 1}), ("EUR", {"rs201": 3})]:
            lens = run(tools.discover(lens="good_news", population=pop, limit=25))
            self.assertEqual(lens.population, pop or "AFR")
            self.assertEqual({i.id: i.clump_size for i in lens.insights
                              if i.id.startswith("rs20")}, expected)

    def test_missing_ld_map_leaves_findings_ungrouped_with_warning(self):
        # An installed EUR map cannot substitute for a missing population.
        for pop in ("AFR", "EUR"):
            if pop == "EUR":
                self.edit("snpedia", "DROP TABLE ld_blocks")
            with self.subTest(pop=pop):
                page = run(tools.query_findings(chrom="6", clump=True, population=pop))
                self.assertEqual(page.total_matches, 3)
                self.assertFalse(page.clumped)
                self.assertIn(f"{pop} LD map", page.suggestion)
                self.assertTrue(all(f.clump_id is None and f.clump_size == 1
                                    and not f.clump_members for f in page.findings))
                for lens in ("good_news", "highlights"):
                    out = run(tools.discover(lens=lens, population=pop, limit=25))
                    self.assertEqual(sum(f"{pop} LD map" in n for n in out.notes), 1)
                    if lens == "good_news":
                        self.assertEqual(sum(i.id.startswith("rs20") for i in out.insights), 3)

    def test_legacy_ld_population_aliases_are_ambiguous_until_reimport(self):
        # Older builds could leave a stale EUR map beside its replacement.
        self.edit("snpedia", """INSERT INTO ld_blocks VALUES
                  ('6',31000001,32600000,1,'eur'), ('6',32600001,33500000,2,' EUR '),
                  ('6',31000000,33500000,3,'afr')""")
        page = run(tools.query_findings(chrom="6", clump=True))
        self.assertFalse(page.clumped)
        self.assertEqual(page.total_matches, 3)
        self.assertTrue(all(f.clump_id is None for f in page.findings))
        self.assertIn("EUR LD map", page.suggestion)
        lens = run(tools.discover(lens="good_news", population="EUR", limit=25))
        self.assertEqual(sum(i.id.startswith("rs20") for i in lens.insights), 3)
        self.assertTrue(any("EUR LD map" in note for note in lens.notes))

        bed = self.root / "replacement.bed"
        bed.write_text("6\t31000000\t32600000\t1\n6\t32600000\t33500000\t2\n")
        for label in ("eur", " EUR "):
            build_ld_blocks.build(bed, self.paths["snpedia"], label)
            with closing(sqlite3.connect(self.paths["snpedia"])) as db:
                counts = dict(db.execute("SELECT population,count(*) FROM ld_blocks "
                                         "GROUP BY population"))
                self.assertEqual(counts, {"EUR": 2, "afr": 1})
            page = run(tools.query_findings(chrom="6", clump=True, population="EUR"))
            self.assertTrue(page.clumped)
            self.assertEqual([f.id for f in page.findings], ["rs203", "rs202"])
            afr = run(tools.query_findings(chrom="6", clump=True, population="AFR"))
            self.assertEqual([f.id for f in afr.findings], ["rs203"])

    def test_no_gene_or_window_substitution_outside_mapped_blocks(self):
        # The EUR map covers chr6 only. Neither a shared gene nor nearby
        # positions justify folding two chr1 findings into a single signal.
        self.edit("snpedia", "UPDATE gene_lookup SET gene='GENA' WHERE rsid='rs102'")
        self.edit("snpedia", "DELETE FROM gene_lookup WHERE rsid IN ('rs103','rs104')")
        page = run(tools.query_findings(chrom="1", clump=True))
        self.assertEqual({f.id for f in page.findings}, {"rs101", "rs102", "rs103", "rs104"})
        self.assertFalse(page.clumped)
        self.assertTrue(all(f.clump_id is None for f in page.findings))
        self.assertIn("ungrouped", page.suggestion)

    def test_other_ids_cannot_resolve_to_articles(self):
        for pmid in ("rs1001", "PMC1001", "PMID: 1001,1002", "1001x", "10.1001/abc"):
            with self.subTest(pmid=pmid):
                self.assertIsInstance(run(tools.search_literature(pmid=pmid)), ErrorOut)
        for pmid in ("1001", "PMID: 1001", "pmid1001", "  PMID 1001  "):
            with self.subTest(pmid=pmid):
                self.assertEqual(run(tools.search_literature(pmid=pmid)).articles[0].pmid,
                                 "1001")

    def test_variant_drilldown_needs_an_actual_rsid(self):
        self.edit("genome", "UPDATE variants SET rsid='marker101' WHERE rsid='rs101'")
        self.assertEqual(run(tools.query_variant(chrom="1", pos=1010)).next, [])

    def test_keyword_mesh_only_match_requires_a_carried_citation(self):
        self.edit("pubmed", "CREATE TABLE mesh (pmid TEXT, descriptor TEXT, ui TEXT)")
        for pmid in ("1001", "1005"):  # 1005 is only cited by genosets
            self.edit("pubmed", "INSERT INTO mesh VALUES (?, 'Synthetic marker', 'D0001')",
                      (pmid,))
        for indexed in (False, True):
            with self.subTest(indexed=indexed):
                if indexed:
                    self.edit("pubmed", "CREATE VIRTUAL TABLE mesh_fts USING "
                              "fts5(pmid UNINDEXED, descriptor, tokenize='porter')")
                    self.edit("pubmed", "INSERT INTO mesh_fts SELECT pmid, descriptor FROM mesh")
                    self.edit("pubmed", "DELETE FROM mesh")
                out = run(tools.query_findings(keyword="synthetic marker"))
                self.assertEqual([(f.type, f.id, f.variant_id) for f in out.findings],
                                 [("pmid", "1001", "rs106")])

    def test_only_known_retractions_count_as_excluded(self):
        from mcp_server import finding_evidence

        unknown = finding_evidence._Article("11", None, None, None, None, None, None)
        retracted = finding_evidence._Article("12", None, None, None, None, None, True)
        kept, count = finding_evidence._filter_articles([unknown, retracted], False)
        self.assertEqual((kept, count), ({"11": unknown}, 1))

    def test_shared_paper_uses_one_stable_anchor_after_retraction_filter(self):
        # The strongest two citing variants tie. Break the tie by ID and
        # retain the publication metadata even if other papers are excluded.
        self.edit("snpedia", "UPDATE genotype_attrs SET magnitude=2.2 WHERE rsid='rs101'")
        self.edit("pubmed", "CREATE TABLE pub_types(pmid TEXT, pub_type TEXT)")
        self.edit("pubmed", "INSERT INTO pub_types VALUES ('1001','Meta-Analysis')")
        out = run(tools.query_findings(keyword="zebrafishword", include_retracted=False))
        paper, = [f for f in out.findings if f.type == "pmid" and f.id == "1001"]
        self.assertEqual((paper.variant_id, paper.gene), ("rs101", "GENA"))
        self.assertEqual((paper.pub_types, paper.evidence_tier), (["Meta-Analysis"], 4))
        self.assertEqual(out.retracted_excluded, 2)

    def test_retractions_remain_visible_with_a_null_tier(self):
        self.edit("pubmed", "UPDATE articles SET evidence_tier=NULL")
        # A retraction remains known when the quality annotation is unavailable.
        out = run(tools.query_findings(keyword="zebrafishword"))
        flags = {f.id: f.retracted for f in out.findings}
        self.assertIs(flags["1007"], True)
        self.assertIs(flags["1001"], False)
        clean = run(tools.query_findings(keyword="zebrafishword", include_retracted=False))
        self.assertEqual(clean.retracted_excluded, 2)
        self.assertFalse({"1007", "1008"} & {f.id for f in clean.findings})
        self.assertIs(run(tools.search_literature(pmid="1007")).articles[0].retracted, True)
        hidden = run(tools.search_literature(pmid="1007", include_retracted=False))
        self.assertEqual((hidden.articles, hidden.retracted_excluded), ([], 1))

    def test_retractions_count_only_cached_hits_without_a_search_index(self):
        self.edit("pubmed", "DROP TABLE IF EXISTS articles_fts")
        manifest = self.root / "cached.sqlite"
        with closing(sqlite3.connect(manifest)) as db, db:
            db.execute("CREATE TABLE fulltext(pmid TEXT PRIMARY KEY, status TEXT)")
            db.executemany("INSERT INTO fulltext VALUES (?, 'downloaded')", [("1001",), ("1007",)])
        # 1008 also matches and is retracted, but is absent from the cache.
        with patch.dict(os.environ, FULLTEXT_MANIFEST=str(manifest)):
            result = run(tools.search_literature(query="zebrafishword", include_retracted=False))
        self.assertEqual([a.pmid for a in result.articles], ["1001"])
        self.assertEqual((result.total_matches, result.retracted_excluded), (1, 1))

    def test_refresh_rejects_an_obsolete_corpus_before_fetch_or_migration(self):
        # A failed schema check must not change an existing corpus.
        ids = self.root / "pmids"
        ids.write_text("2\n")
        for table, field in (("articles", "retracted"), ("articles", "evidence_tier"),
                             ("mesh", "ui")):
            with self.subTest(field=field):
                path = self.root / f"{field}.sqlite"
                with closing(sqlite3.connect(path)) as db, db:
                    db.executescript(pmid_metadata.DDL)
                    db.execute(f"ALTER TABLE {table} DROP COLUMN {field}")
                    db.execute("INSERT INTO articles(pmid,raw_xml) VALUES ('1','<Article/>')")
                    db.execute("INSERT INTO mesh(pmid,descriptor) VALUES ('1','original')")
                with patch.object(pmid_metadata, "fetch_batch") as fetch:
                    self.assertNotEqual(pmid_metadata.main([str(ids), "-o", str(path)]), 0)
                    fetch.assert_not_called()
                rebuild = build_mesh.backfill if table == "mesh" else build_pubtypes.build
                with self.assertRaises(sqlite3.OperationalError):
                    rebuild(str(path))
                with closing(sqlite3.connect(path)) as db:
                    self.assertNotIn(field, {r[1] for r in db.execute(f"PRAGMA table_info({table})")})
                    self.assertEqual(db.execute("SELECT descriptor FROM mesh").fetchall(),
                                     [("original",)])

    def test_current_corpus_extends_without_losing_retractions(self):
        path = self.root / "current.sqlite"
        article = """<PubmedArticle><MedlineCitation><PMID>1</PMID><Article>
                     <PublicationTypeList><PublicationType>Retracted Publication</PublicationType>
                     </PublicationTypeList></Article></MedlineCitation></PubmedArticle>"""
        with closing(sqlite3.connect(path)) as db, db:
            db.executescript(pmid_metadata.DDL)
            db.execute("INSERT INTO articles(pmid,raw_xml,evidence_tier,retracted) "
                       "VALUES ('1',?,1,1)", (article,))
        ids = self.root / "pmids"
        ids.write_text("2\n")
        new = article.replace(">1<", ">2<").replace("Retracted Publication", "Meta-Analysis")
        response = f"<PubmedArticleSet>{new}</PubmedArticleSet>".encode()
        with patch.object(pmid_metadata.ncbi, "request", return_value=response):
            self.assertEqual(pmid_metadata.main([str(ids), "-o", str(path)]), 0)
        with closing(sqlite3.connect(path)) as db:
            records = db.execute("SELECT pmid,evidence_tier,retracted FROM articles "
                                 "ORDER BY pmid").fetchall()
        self.assertEqual(records, [("1", 1, 1), ("2", 4, 0)])

    def test_unrelated_pages_cannot_match_an_rsid_by_numeric_suffix(self):
        self.edit("snpedia", "INSERT INTO snpedia_pages VALUES (999,'Gs101','now',?)",
                  (json.dumps({"revisions": [{"*": "uniquesearchword"}]}),))
        for indexed in (False, True):
            with self.subTest(indexed=indexed):
                if indexed:
                    with closing(sqlite3.connect(self.paths["snpedia"])) as db, db:
                        build_search_index.build_snpedia_fts(db)
                self.assertEqual(run(tools.query_findings(keyword="uniquesearchword")).findings, [])
                found = run(tools.query_findings(keyword="rs101")).findings
                self.assertIn("rs101", [f.id for f in found])

    def test_population_rebuild_failure_preserves_existing_frequencies(self):
        path = self.root / "prior.db"
        with closing(sqlite3.connect(path)) as db:
            db.executescript("""
                CREATE TABLE pop_freq(rsid, population, genotype, freq);
                INSERT INTO pop_freq VALUES ('rs1','EUR','A;G',0.2);
                CREATE TABLE snpedia_pages(title, raw_json);
                INSERT INTO snpedia_pages VALUES ('Rs1','{}');
            """)
        with patch.object(build_pop_freq, "_wikitext", side_effect=ValueError("broken page")):
            with self.assertRaisesRegex(ValueError, "broken page"):
                build_pop_freq.build_pop_freq(str(path))
        with closing(sqlite3.connect(path)) as db:
            self.assertEqual(db.execute("SELECT freq FROM pop_freq").fetchall(), [(0.2,)])

    def test_population_genotypes_use_same_strand_as_the_finding(self):
        page = """{{Rsnum|rsid=123|Orientation=plus|StabilizedOrientation=minus}}
{{population diversity
| geno1=(A;A)
| geno2=(A;C)
| geno3=(C;C)
| CEU | 30 | 40 | 30
| JPT | 30 |    | 70
| CHB | 25 | 50 | 25
}}"""
        geno = "{{Genotype|rsid=123|allele1=A|allele2=C}}"
        for pid, title, body in [(997, "Rs123", page), (998, "Rs123(A;C)", geno)]:
            self.edit("snpedia", "INSERT INTO snpedia_pages VALUES (?,?,'now',?)",
                      (pid, title, json.dumps({"revisions": [{"*": body}]})))
        self.edit("genome", """INSERT INTO variants (chrom,pos,rsid,ref,alt,gt)
                  VALUES ('1', 123, 'rs123', 'T', 'G', '0/1')""")
        build_snpedia_db.derive(self.paths["snpedia"])
        build_pop_freq.build_pop_freq(self.paths["snpedia"])
        for pop, expected in (("EUR", 0.4), ("EAS", 0.5)):
            with self.subTest(pop=pop):
                f = run(tools.query_findings(rsid="rs123", population=pop)).findings[0]
                self.assertEqual(f.population_geno_freq, expected)

    def test_chip_ids_do_not_become_rsids(self):
        """SNPedia files variants without an rsID under 23andMe's ID. Its digits are the
        rsID of an unrelated variant, whose carriers were shown the wrong disease."""
        geno = "{{Genotype|%sallele1=A|allele2=G|magnitude=6|repute=Bad|summary=%s}}"
        for pid, title, body in [
                (990, "I5000123(A;G)", geno % ("", "of the chip ID")),
                (991, "I5000124(A;G)", geno % ("rsid=i5000123|", "of the chip ID")),
                (992, "Rs5000123(A;G)", geno % ("", "of the rsID")),
                (993, "I5000125(A;G)", geno % ("rsid=5000125|", "named by its template")),
                (994, "I5000123", "{{Rsnum|StabilizedOrientation=minus}}")]:
            self.edit("snpedia", "INSERT INTO snpedia_pages VALUES (?,?,'now',?)",
                      (pid, title, json.dumps({"revisions": [{"*": body}]})))
        for pos in (5000123, 5000125):
            self.edit("genome", """INSERT INTO variants (chrom,pos,rsid,ref,alt,gt)
                      VALUES ('1', ?, ?, 'A', 'G', '0/1')""", (pos, f"rs{pos}"))
        # A deployed catalog is repaired from its stored pages. The dump is not on the box.
        with redirect_stderr(io.StringIO()):
            self.assertEqual(build_snpedia_db.main(
                ["--dump", str(self.root / "absent"), "-o", self.paths["snpedia"]]), 0)
        for rsid, summary in (("rs5000123", "of the rsID"),
                              ("rs5000125", "named by its template")):
            found = run(tools.query_findings(rsid=rsid)).findings
            self.assertEqual([f.summary for f in found], [summary])

    def test_one_copy_on_x_is_found_and_not_ranked_among_pairs(self):
        """A man's X may be called as `1`. Dropping it hid X-linked findings. A population
        table lists pairs, so it cannot say how rare the single allele is."""
        for page in [("rs6152", "A", "", 3.0, "Good", "one copy", "plus"),
                     ("rs6152", "A", "A", 3.5, "Good", "two copies", "plus"),
                     ("rs1050828", "T", "T", 5.0, "Bad", "listed as a pair only", "plus")]:
            self.edit("snpedia", "INSERT INTO genotype_attrs VALUES (?,?,?,?,?,?,?)", page)
        self.edit("snpedia", "INSERT INTO pop_freq VALUES ('rs6152','EUR','A;A',0.1), "
                             "('rs1050828','EUR','T;T',0.01)")
        self.edit("snpedia", "INSERT INTO genoset_attrs VALUES "
                             "('gs9004',4.0,'Bad','one copy counts','and(rs1050828(T),rs6152(A))')")
        self.edit("genome", """INSERT INTO variants (chrom,pos,rsid,ref,alt,gt) VALUES
                  ('X', 66765627, 'rs6152', 'G', 'A', '1'),
                  ('X', 153764217, 'rs1050828', 'C', 'T', '1')""")

        def shown(rsid):
            return [(f.genotype, f.summary, f.population_geno_freq, f.frequency_flag)
                    for f in run(tools.query_findings(rsid=rsid, population="EUR")).findings]

        self.assertEqual(shown("rs6152"), [("(A)", "one copy", None, None)])
        self.assertEqual(shown("rs1050828"), [("(T)", "listed as a pair only", None, None)])
        cards = {i.id: i for i in run(tools.discover(lens="risks", population="EUR", limit=25,
                                                     min_evidence="D")).insights}
        self.assertIsNone(cards["rs1050828"].rarity)
        self.assertNotIn("genotype_not_in_population_table", cards["rs1050828"].caveats)
        self.assertIn("gs9004", cards)
        self.edit("genome", "UPDATE variants SET gt='1/1' WHERE chrom='X'")
        self.assertEqual(shown("rs6152"), [("(A;A)", "two copies", 0.1, None)])

    def test_two_variants_of_one_record_match_their_page(self):
        self.edit("snpedia", "INSERT INTO genotype_attrs VALUES "
                             "('rs900','A','T',3,'Bad','both variants','plus')")
        self.edit("genome", """INSERT INTO variants (chrom,pos,rsid,ref,alt,gt) VALUES
                  ('5', 900, 'rs900', 'G', 'A', '1/0'), ('5', 900, 'rs900', 'G', 'T', '0/1')""")
        found = run(tools.query_findings(rsid="rs900")).findings
        self.assertEqual([(f.genotype, f.summary) for f in found], [("(A;T)", "both variants")])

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
                self.assertIs(findings._gs_fires("gs1", {"rs1": ["A", "G"]},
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
