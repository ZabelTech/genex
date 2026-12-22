"""Public-boundary checks for standalone catalog builders using synthetic inputs."""

from __future__ import annotations

import gzip
import io
import json
import os
import sqlite3
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from contextlib import closing, redirect_stderr
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError

import build_gene_lookup
import build_litvar
import build_mesh
import build_snpedia_db
import ncbi_eutils
import pmc_fulltext
import pmid_metadata


class WikiRevisionTests(unittest.TestCase):
    def test_revision_text_handles_both_export_formats_and_missing_pages(self):
        for revision in ({"*": "text"}, {"slots": {"main": {"*": "text"}}}):
            page = json.dumps({"revisions": [revision, {"*": "older"}]})
            self.assertEqual(build_snpedia_db.wikitext(page), "text")
        for raw in (None, "invalid", "{}", '{"revisions": []}'):
            self.assertIsNone(build_snpedia_db.wikitext(raw))

    def test_invalid_revision_structure_cannot_become_display_text(self):
        for revisions in ({"*": "text"}, [None], [{"slots": {"main": []}}], [{"*": 42}]):
            with self.subTest(revisions=revisions), self.assertRaises(TypeError):
                build_snpedia_db.wikitext(json.dumps({"revisions": revisions}))


class SnpediaDumpTests(unittest.TestCase):
    def test_a_truncated_dump_never_replaces_the_catalog(self):
        """A dump cut off by an aborted download loaded without an error. Its last pages were
        missing, and the previous catalog was already gone."""
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        out, dump, shell = root / "snpedia.db", root / "dump.sql.gz", root / "sqlite3"
        out.write_text("previous")
        shell.write_text('#!/bin/sh\ncat > "$1"\n')  # no sqlite3 shell needed here
        shell.chmod(0o755)
        self.enterContext(patch.dict(os.environ, PATH=f"{root}:{os.environ['PATH']}"))
        self.enterContext(redirect_stderr(io.StringIO()))
        whole = gzip.compress(b"INSERT;\n" * 1000)
        dump.write_bytes(whole[:-12])
        with self.assertRaises(SystemExit):
            build_snpedia_db.load_dump(str(dump), str(out))
        self.assertEqual(out.read_text(), "previous")
        dump.write_bytes(whole)
        build_snpedia_db.load_dump(str(dump), str(out))
        self.assertEqual(out.read_bytes(), b"INSERT;\n" * 1000)


class GeneLookupBuildTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.db = self.root / "snpedia.db"
        self.reference = self.root / "dbsnp.vcf"
        self.reference.touch()
        self.stderr = self.enterContext(redirect_stderr(io.StringIO()))
        with closing(sqlite3.connect(self.db)) as conn:
            conn.execute("CREATE TABLE genotype_attrs(rsid TEXT)")
            conn.executemany("INSERT INTO genotype_attrs VALUES (?)",
                             (("rs1",), ("rs2",), ("rs1",), (None,)))
            conn.commit()

    def seed_lookup(self):
        with closing(sqlite3.connect(self.db)) as conn:
            conn.executescript(
                "CREATE TABLE gene_lookup(rsid TEXT PRIMARY KEY, gene TEXT);"
                "INSERT INTO gene_lookup VALUES ('rs1','BEFORE');"
                "CREATE TABLE snpedia_loci(rsid TEXT,chrom TEXT,pos INTEGER,ref TEXT,alt TEXT);"
                "INSERT INTO snpedia_loci VALUES ('rs1','1',1,'C','A');")

    def snapshot(self):
        with closing(sqlite3.connect(self.db)) as conn:
            names = {name for (name,) in conn.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")}
            snapshot = {}
            if "gene_lookup" in names:
                snapshot["gene_lookup"] = conn.execute(
                    "SELECT * FROM gene_lookup ORDER BY rsid").fetchall()
            if "snpedia_loci" in names:
                snapshot["snpedia_loci"] = conn.execute(
                    "SELECT * FROM snpedia_loci ORDER BY rsid,pos").fetchall()
            return snapshot

    def reap_test_child(self, proc):
        if proc.poll() is None:
            proc.kill()
        proc.wait(timeout=5)
        proc.stdout.close()

    def run_builder(self, output, *, status=0, hold_open=False):
        rows = self.root / "bcftools-result.tsv"
        rows.write_text(output)
        popen = subprocess.Popen
        spawned = []

        def start_child(command, **kwargs):
            self.assertEqual(command[:3], ["bcftools", "query", "-i"])
            ids = Path(command[3].removeprefix("ID=@"))
            self.assertCountEqual(ids.read_text().splitlines(), ["rs1", "rs2"])
            script = ("import pathlib, sys, time; "
                      "sys.stdout.write(pathlib.Path(sys.argv[1]).read_text()); "
                      "sys.stdout.flush(); time.sleep(int(sys.argv[3])); "
                      "sys.exit(int(sys.argv[2]))")
            proc = popen([sys.executable, "-c", script, str(rows), str(status),
                          "30" if hold_open else "0"], **kwargs)
            self.addCleanup(self.reap_test_child, proc)
            spawned.append((proc, ids))
            return proc

        with patch.object(build_gene_lookup.subprocess, "Popen", side_effect=start_child):
            rc = build_gene_lookup.main(["--dbsnp", str(self.reference), "--snpedia", str(self.db)])
        [(process, ids)] = spawned
        self.assertIsNotNone(process.poll())
        self.assertTrue(process.stdout.closed)
        self.assertFalse(ids.exists())
        return rc

    def test_nonzero_exit_rolls_back_streamed_batches_and_allows_retry(self):
        self.seed_lookup()
        before = self.snapshot()
        partial = "".join(f"rs1\t1\t{p}\tA\tG\tNEW:1\n" for p in range(1, 5002))
        self.assertEqual(self.run_builder(partial, status=7), 1)
        self.assertIn("bcftools exited 7", self.stderr.getvalue())
        self.assertEqual(self.snapshot(), before)

        valid = ("rs1\t1\t12\tA\tG\tFIRST:1|SECOND:2|FIRST:1\n"
                 "rs1\t1\t12\tA\tG\tLATER:3\n"
                 "rs2\tX\t30\tC\tT\t.\n")
        self.assertEqual(self.run_builder(valid), 0)
        self.assertEqual(self.snapshot(), {
            "gene_lookup": [("rs1", "FIRST/SECOND")],
            "snpedia_loci": [("rs1", "1", 12, "A", "G"), ("rs2", "X", 30, "C", "T")],
        })

    def test_failed_first_build_leaves_lookup_tables_absent(self):
        self.assertEqual(self.run_builder("rs1\t1\t1\tC\tA\tNEW:1\n", status=2), 1)
        self.assertEqual(self.snapshot(), {})
        self.assertEqual(self.run_builder(""), 0)
        self.assertEqual(self.snapshot(), {"gene_lookup": [], "snpedia_loci": []})

    def test_malformed_stream_rolls_back_and_reaps_running_child(self):
        self.seed_lookup()
        before = self.snapshot()
        bad_width = "rs2\t1"
        bad_positions = [f"rs2\t1\t{pos}\tA\tT\t."
                         for pos in ("invalid", "0", "-1", str(2**63))]
        for malformed in (bad_width, *bad_positions):
            with self.subTest(malformed=malformed):
                output = f"rs1\t1\t12\tA\tG\tFIRST:1\n{malformed}\n"
                self.assertEqual(self.run_builder(output, hold_open=malformed == bad_width), 1)
                self.assertIn("bcftools output line 2", self.stderr.getvalue())
                self.assertEqual(self.snapshot(), before)

    def test_sqlite_write_failure_preserves_both_prior_tables(self):
        self.seed_lookup()
        before = self.snapshot()
        connect = sqlite3.connect

        def write_denied(action, name, *_):
            if action == sqlite3.SQLITE_INSERT and name == "snpedia_loci":
                return sqlite3.SQLITE_DENY
            return sqlite3.SQLITE_OK

        def connect_with_write_failure(*args, **kwargs):
            conn = connect(*args, **kwargs)
            conn.set_authorizer(write_denied)
            return conn

        with patch.object(build_gene_lookup.sqlite3, "connect",
                          side_effect=connect_with_write_failure):
            self.assertEqual(self.run_builder("rs1\t1\t1\tC\tA\tNEW:1\n"), 1)
        self.assertIn("not authorized", self.stderr.getvalue())
        self.assertEqual(self.snapshot(), before)


class OfflineLiteratureInputsTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.stderr = self.enterContext(redirect_stderr(io.StringIO()))

    def test_litvar_preserves_distinct_pairs_order_and_raw_counts(self):
        src, db = self.root / "source.gz", self.root / "litvar.db"
        src.write_bytes(gzip.compress(
            b'[\n{"rsid":"RS002","pmids":[19,"17",19]},\n'
            b'not-json\n{"rsid":"rs1","pmids":[23]},\n'
            b'{"rsid":"rs2","pmids":[19,29]},\n{"rsid":"rs9","pmids":[]}\n]\n'))
        with patch.object(build_litvar, "INSERT_BATCH", 2):
            self.assertEqual(build_litvar.build(str(src), str(db)), (3, 4))
        with closing(sqlite3.connect(db)) as conn:
            self.assertEqual(conn.execute("SELECT rsid, pmid FROM rsid2pmid ORDER BY rowid")
                             .fetchall(), [("rs2", "19"), ("rs2", "17"),
                                           ("rs1", "23"), ("rs2", "29")])
            meta = dict(conn.execute("SELECT key, value FROM meta"))
        self.assertEqual(set(meta), {"source", "built_utc", "rsid_variants", "pairs", "pairs_raw"})
        self.assertEqual((meta["rsid_variants"], meta["pairs"], meta["pairs_raw"]), ("3", "4", "6"))

    def test_litvar_reports_malformed_records_without_losing_valid_pmids(self):
        src, db = self.root / "source.gz", self.root / "litvar.db"
        src.write_bytes(gzip.compress(
            b'[]\nnull\n17\nnot-json\n{"rsid":"rs3","pmids":"84"}\n'
            b'{"rsid":"rs4","pmids":{"84":1}}\n'
            b'{"pmids":[84]}\n{"rsid":"rs8"}\n'
            b'{"rsid":"rs1","pmids":[17,"23","",null,true,{"pmid":99},-14,1.2]}\n'
            b'{"rsid":"rs2","pmids":["invalid"]}\n{"rsid":"rs1","pmids":[17]}\n'))
        self.assertEqual(build_litvar.build(str(src), str(db)), (2, 2))
        with closing(sqlite3.connect(db)) as conn:
            self.assertEqual(conn.execute("SELECT rsid, pmid FROM rsid2pmid ORDER BY rowid")
                             .fetchall(), [("rs1", "17"), ("rs1", "23")])
            meta = dict(conn.execute("SELECT key, value FROM meta"))
        self.assertEqual((meta["rsid_variants"], meta["pairs"], meta["pairs_raw"]), ("2", "2", "3"))
        self.assertIn("6 malformed LitVar record(s) and 7 invalid PMID value(s)",
                      self.stderr.getvalue())

    def test_empty_litvar_dump_writes_a_queryable_empty_index(self):
        src, db = self.root / "source.gz", self.root / "litvar.db"
        src.write_bytes(gzip.compress(b"\n[\n]\n"))
        self.assertEqual(build_litvar.build(str(src), str(db)), (0, 0))
        with closing(sqlite3.connect(db)) as conn:
            self.assertEqual(conn.execute("SELECT * FROM rsid2pmid ORDER BY rsid").fetchall(), [])
            self.assertEqual(dict(conn.execute("SELECT key, value FROM meta"))["pairs_raw"], "0")

    def test_mesh_backfill_preserves_prior_rows_only_for_failed_parses(self):
        db = self.root / "pubmed.db"
        valid_xml = ("<PubmedArticle><MeshHeadingList><MeshHeading>"
                     '<DescriptorName UI="D00" MajorTopicYN="Y">Updated</DescriptorName>'
                     "</MeshHeading></MeshHeadingList></PubmedArticle>")
        with closing(sqlite3.connect(db)) as conn:
            conn.execute("CREATE TABLE articles (pmid TEXT PRIMARY KEY, raw_xml TEXT)")
            conn.execute("CREATE TABLE mesh (pmid TEXT, descriptor TEXT, major INTEGER, ui TEXT)")
            conn.executemany("INSERT INTO articles VALUES (?,?)", [
                ("11", "<malformed"), ("12", valid_xml), ("13", "<PubmedArticle/>"),
            ])
            conn.executemany("INSERT INTO mesh VALUES (?,?,?,?)", [
                ("11", "Retained", 1, "D11"), ("12", "Replaced", 0, "D12"),
                ("13", "Removed", 0, "D13"),
            ])
            conn.commit()
        for attempt in range(2):
            with self.subTest(attempt=attempt):
                self.assertEqual(build_mesh.backfill(str(db)), (2, 1))
                with closing(sqlite3.connect(db)) as conn:
                    self.assertEqual(conn.execute(
                        "SELECT pmid, descriptor, major, ui FROM mesh ORDER BY pmid"
                    ).fetchall(), [("11", "Retained", 1, "D11"), ("12", "Updated", 1, "D00")])

    def test_ncbi_http_retries_transient_status_then_returns_body(self):
        url = "https://offline.example/test"
        with patch.object(ncbi_eutils.urllib.request, "urlopen", side_effect=[
            HTTPError(url, 503, "unavailable", {}, None), io.BytesIO(b"ok")
        ]) as open_url, patch.object(ncbi_eutils.time, "sleep") as sleep:
            self.assertEqual(ncbi_eutils.request(url, user_agent="offline", min_interval=0), b"ok")
        self.assertEqual(open_url.call_count, 2)
        sleep.assert_called_once_with(1)

    def test_license_falls_back_to_inline_text_and_ali_reference(self):
        for reference in ('<ali:license_ref>urn:test</ali:license_ref>',
                          '<ali:license_ref xlink:href="urn:test"/>'):
            article = ET.fromstring(
                '<article xmlns:ali="http://www.niso.org/schemas/ali/1.0/" '
                'xmlns:xlink="http://www.w3.org/1999/xlink"><permissions><license>'
                '<license-p>Use  <bold>with</bold> credit</license-p>'
                f'{reference}</license></permissions></article>')
            self.assertEqual(pmc_fulltext.extract_license(article), ("Use with credit", "urn:test"))

    def test_an_article_never_takes_the_ids_of_a_work_it_cites(self):
        # The PMCID decides which full text is downloaded and shown for this article.
        cited = ("<ReferenceList><Reference><ArticleIdList><ArticleId IdType='doi'>10.1/cited"
                 "</ArticleId><ArticleId IdType='pmc'>PMC9</ArticleId></ArticleIdList>"
                 "</Reference></ReferenceList>")

        def ids(text):
            record = pmid_metadata.parse_article(ET.fromstring(text))
            return record["pmcid"], record["doi"]

        def article(own="", location=""):
            return ("<PubmedArticle><MedlineCitation><PMID>1</PMID><Article>"
                    f"{location}</Article></MedlineCitation><PubmedData><ArticleIdList>"
                    f"<ArticleId IdType='pubmed'>1</ArticleId>{own}</ArticleIdList>{cited}"
                    "</PubmedData></PubmedArticle>")

        self.assertEqual(ids(article()), (None, None))
        self.assertEqual(ids(article(location="<ELocationID EIdType='doi'>10.1/own"
                                              "</ELocationID>")), (None, "10.1/own"))
        self.assertEqual(ids(article("<ArticleId IdType='pmc'>PMC1</ArticleId>"
                                     "<ArticleId IdType='doi'>10.1/own</ArticleId>")),
                         ("PMC1", "10.1/own"))
        own = "<ArticleIdList><ArticleId IdType='pmc'>PMC2</ArticleId></ArticleIdList>"
        for book in (f"<BookDocument><PMID>1</PMID>{own}{cited}</BookDocument>",
                     f"<BookDocument><PMID>1</PMID>{cited}</BookDocument>"
                     f"<PubmedBookData>{own}</PubmedBookData>"):
            self.assertEqual(ids(f"<PubmedBookArticle>{book}</PubmedBookArticle>"),
                             ("PMC2", None))

    def test_id_converter_separates_confirmed_misses_from_retryable_errors(self):
        records = [{"pmid": 11, "pmcid": 111}, {"requested-id": "12", "status": "ok"},
                   {"pmid": 13, "pmcid": "malformed"}, {"pmid": 99, "pmcid": "PMC199"}]
        with patch.object(pmc_fulltext.ncbi, "get_json", return_value={"records": records}):
            resolved = pmc_fulltext.resolve_pmcids(["11", "12", "13"], {}, 0)
        self.assertEqual(resolved, {"11": "111", "12": None})

    def test_fulltext_retries_failed_items_in_a_later_run_without_losing_manifest_rows(self):
        txt, report = self.root / "pmids.txt", self.root / "report.json"
        out = self.root / "fulltext"
        txt.write_text("11\n12\n11\nbad\n13\n")
        args = [str(txt), "--outdir", str(out), "--report", str(report), "--workers", "1"]
        exact_xml = b"<article><body>sample</body></article>"
        with patch.object(pmc_fulltext, "resolve_pmcids",
                          return_value={"11": "PMC111", "13": None}), \
                patch.object(pmc_fulltext, "s3_fetch_fulltext",
                             return_value=("downloaded", exact_xml, "cc", None, None)):
            self.assertEqual(pmc_fulltext.main(args), 0)
        self.assertEqual(json.loads(report.read_text()),
                         {"requested": 3, "completed": 1, "unavailable": 1, "failed": 1})
        txt.write_text("12\n")
        with patch.object(pmc_fulltext, "resolve_pmcids", return_value={"12": "PMC112"}), \
                patch.object(pmc_fulltext, "s3_fetch_fulltext",
                             return_value=("downloaded", exact_xml, None, None, None)):
            self.assertEqual(pmc_fulltext.main(args), 0)
        with closing(sqlite3.connect(out / "manifest.sqlite")) as conn:
            self.assertEqual(conn.execute("SELECT pmid, status, path FROM fulltext ORDER BY pmid")
                             .fetchall(), [("11", "downloaded", "PMC111.xml"),
                                           ("12", "downloaded", "PMC112.xml"),
                                           ("13", "no_pmcid", None)])
            self.assertEqual(dict(conn.execute("SELECT key, value FROM meta"))["requested"], "1")
        self.assertEqual((out / "PMC111.xml").read_bytes(), exact_xml)
        self.assertEqual((out / "PMC112.xml").read_bytes(), exact_xml)

    def test_fulltext_leaves_malformed_id_converter_records_retryable(self):
        txt, report = self.root / "pmids.txt", self.root / "report.json"
        out = self.root / "fulltext"
        txt.write_text("11\n12\n13\n14\n15\n16\n17\n")
        args = [str(txt), "--outdir", str(out), "--report", str(report), "--workers", "1"]
        data = [
            ["malformed response"],
            {"status": "ok", "records": [
                None, {"pmid": 14, "pmcid": "PMC114"},
                {"pmid": "15", "errmsg": "not found"},
                {"pmid": "16"},
            ]},
            {"status": "ok", "records": {"pmid": "17", "pmcid": "PMC117"}},
        ]
        xml = b"<article><body>sample</body></article>"
        with patch.object(pmc_fulltext, "IDCONV_BATCH", 3), \
                patch.object(pmc_fulltext.ncbi, "get_json", side_effect=data), \
                patch.object(pmc_fulltext, "s3_fetch_fulltext",
                             return_value=("downloaded", xml, None, None, None)) as fetch:
            self.assertEqual(pmc_fulltext.main(args), 0)
        fetch.assert_called_once_with("PMC114")
        self.assertEqual(json.loads(report.read_text()),
                         {"requested": 7, "completed": 1, "unavailable": 1, "failed": 5})
        with closing(sqlite3.connect(out / "manifest.sqlite")) as conn:
            self.assertEqual(dict(conn.execute("SELECT pmid, status FROM fulltext")), {
                "11": "error", "12": "error", "13": "error", "14": "downloaded",
                "15": "no_pmcid", "16": "error", "17": "error",
            })

        txt.write_text("16\n")
        with patch.object(pmc_fulltext.ncbi, "get_json", return_value={
            "records": [{"pmid": "16", "pmcid": "PMC116"}],
        }), patch.object(pmc_fulltext, "s3_fetch_fulltext",
                         return_value=("downloaded", xml, None, None, None)):
            self.assertEqual(pmc_fulltext.main(args), 0)
        with closing(sqlite3.connect(out / "manifest.sqlite")) as conn:
            self.assertEqual(conn.execute(
                "SELECT status, path FROM fulltext WHERE pmid='16'").fetchone(),
                ("downloaded", "PMC116.xml"))

    def test_fulltext_empty_or_unparseable_input_returns_usage(self):
        txt = self.root / "pmids.txt"
        txt.write_text("\ninvalid\n")
        with patch.object(pmc_fulltext, "resolve_pmcids") as resolve:
            self.assertEqual(pmc_fulltext.main([str(txt), "--outdir", str(self.root / "out")]), 2)
        resolve.assert_not_called()
        self.assertFalse((self.root / "out").exists())
