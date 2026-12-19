"""Public-boundary checks for standalone catalog builders using synthetic inputs."""

from __future__ import annotations

import gzip
import io
import json
import sqlite3
import tempfile
import unittest
import xml.etree.ElementTree as ET
from contextlib import closing, redirect_stderr
from pathlib import Path
from unittest.mock import patch
from urllib.error import HTTPError

import build_litvar
import build_mesh
import build_snpedia_db
import ncbi_eutils
import pmc_fulltext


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
