"""Outbound attempts made by the actual worker children, including after restart."""
from concurrent.futures import Future
from contextlib import closing
from itertools import product
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

from fastapi.testclient import TestClient

import webapp
from tests.test_variant_identity import CATALOG_META
from tests.test_review_ingest import VCF


# Inject at interpreter startup, before imports by any child. Block setup.sh
# before it can launch a downloader, and deny all sockets even with the fake
# HTTP responses. The blocked run uses real urlopen up to urllib's audit event.
CHILD_GUARD = r'''
import io, os, sys, urllib.parse, urllib.request
from pathlib import Path

script = Path(sys.argv[0]).name
def record(event):
    with open(os.environ["ATTEMPTS"], "a") as out:
        print(script, event, file=out)

def request(url, data):
    parts = urllib.parse.urlsplit(url)
    params = urllib.parse.parse_qs(data.decode() if data else parts.query)
    ids = params.get("id", params.get("ids", []))
    record(parts.netloc + parts.path + (" " + ",".join(ids) if ids else ""))

def guard(event, args):
    if event == "urllib.Request":
        request(*args[:2])
        raise RuntimeError("HTTP blocked")
    if event == "socket.gethostname":  # coverage's local filename, no DNS or socket
        return
    if event.startswith("socket.") or event == "subprocess.Popen":
        record(event)
        raise RuntimeError("network and subprocesses blocked")

sys.addaudithook(guard)
record("started")
if "COVERAGE_PROCESS_START" in os.environ:
    import coverage
    coverage.process_startup()

def respond(req, **kwargs):
    request(req.full_url, req.data)
    path = urllib.parse.urlsplit(req.full_url).path
    if path.endswith("elink.fcgi"):
        body = b'{"linksets":[{"ids":[10],"linksetdbs":[{"linkname":"snp_pubmed","links":[123]}]}]}'
    elif path.endswith("efetch.fcgi"):
        body = (b"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>123</PMID></MedlineCitation>"
                b"<PubmedData><ArticleIdList><ArticleId IdType='pmc'>PMC456</ArticleId>"
                b"</ArticleIdList></PubmedData></PubmedArticle></PubmedArticleSet>")
    elif "idconv" in path:
        body = b'{"records":[{"pmid":"123","pmcid":"PMC456"}]}'
    else:
        body = b"<article/>"
    response = io.BytesIO(body)
    response.status = 200
    return response

if os.environ["STUB_HTTP"] == "1":
    urllib.request.urlopen = respond
'''

ELINK = "rsid_to_pmid.py eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi 10"
EFETCH = "pmid_metadata.py eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi 123"
CONVERT = "pmc_fulltext.py www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/ 123"
DOWNLOAD = "pmc_fulltext.py pmc-oa-opendata.s3.amazonaws.com/PMC456.1/PMC456.1.xml"
FIELDS = ("remote_dbsnp", "remote_metadata", "remote_fulltext")


class EnrichmentPolicy(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        (self.root / "sitecustomize.py").write_text(CHILD_GUARD)
        self.trace = self.root / "trace"
        self.indexes = (self.root / "litvar.db", self.root / "snpedia.db")
        self.enterContext(patch.object(webapp, "LITVAR_DB", self.indexes[0]))
        self.enterContext(patch.object(webapp, "SNPEDIA_DB", self.indexes[1]))
        self.enterContext(patch.object(webapp, "UPLOADS", self.root / "uploads"))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ,
            GENOSCOPE_REQUIRE_AUTH="0", FLY_APP_NAME="", GENOSCOPE_KEEPAWAKE_URL="",
            ALLELE_FREQ_SITES=str(self.root / "absent.vcf.gz"), SNPEDIA_DB=str(self.root / "absent"),
            PYTHONPATH=os.pathsep.join((str(self.root), str(webapp.SCRIPT_DIR))),
            ATTEMPTS=str(self.trace), STUB_HTTP="0", NCBI_API_KEY="", NCBI_EMAIL=""))
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def upload(self, **fields):
        with patch.object(webapp._executor, "submit", return_value=Future()):
            response = self.client.post("/upload", files={"file": ("sample.vcf", VCF)}, data=fields)
        self.assertEqual(response.status_code, 202, response.text)
        directory = webapp._job_dir(response.json()["job_id"])
        with closing(sqlite3.connect(directory / "result.sqlite")) as db, db:
            db.executescript(webapp.DDL + CATALOG_META)
            db.execute("INSERT INTO meta VALUES ('published_ns','pending')")
            db.execute("INSERT INTO variants (chrom,pos,ref,alt,rsid,rsid_status) "
                       "VALUES ('1',100,'A','G','rs10','matched')")
        # Resume at the enrichment boundary with no in-memory decisions.
        webapp._jobs.clear()
        self.trace.write_text("")
        return webapp._Upload(directory.name, directory / "input.vcf", directory)

    def run_literature(self, worker):
        webapp._run_literature(worker.job_id, worker.directory, worker.log_path, worker.log, 1)

    def indexes_present(self, litvar, snpedia, *, hit=True):
        for index, present in zip(self.indexes, (litvar, snpedia)):
            index.unlink(missing_ok=True)
            if present:
                with closing(sqlite3.connect(index)) as db, db:
                    db.execute("CREATE TABLE rsid2pmid(rsid TEXT,pmid TEXT)")
                    if hit:
                        db.execute("INSERT INTO rsid2pmid VALUES ('rs10','123')")

    def check_attempts(self, expected, started):
        lines = self.trace.read_text().splitlines()
        self.assertEqual([line for line in lines if not line.endswith(" started")], expected)
        self.assertEqual([line.split()[0] for line in lines if line.endswith(" started")], started)

    def test_omitted_fields_with_network_blocked(self):
        for indexes in product((False, True), repeat=2):
            with self.subTest(indexes=indexes):
                self.indexes_present(*indexes)
                worker = self.upload()
                self.run_literature(worker)
                self.check_attempts([], ["rsid_to_pmid.py"] if any(indexes) else [])

    def test_missing_sites_cannot_start_a_download(self):
        worker = self.upload()
        worker.enrich(1)
        self.check_attempts([], ["prepare_catalogs.py", "build_prs_precomputed.py",
                                 "build_allele_freq.py", "build_genome_summary.py"])
        self.assertIn("prepare_catalogs.py --skip-sites", worker.log_path.read_text())

    def test_every_index_and_permission_combination(self):
        os.environ["STUB_HTTP"] = "1"
        for litvar, snpedia in product((False, True), repeat=2):
            self.indexes_present(litvar, snpedia)
            for choices in product((False, True), repeat=3):
                with self.subTest(litvar=litvar, snpedia=snpedia, choices=choices):
                    fields = dict(zip(FIELDS, choices))
                    worker = self.upload(**{k: "on" for k, v in fields.items() if v})
                    record = json.loads((worker.directory / "enrichment.json").read_text())
                    self.assertEqual(record, {"job_id": worker.job_id, **fields})
                    self.run_literature(worker)
                    dbsnp, metadata, fulltext = choices
                    expected, scripts = [], []
                    if litvar or snpedia or dbsnp:
                        scripts.append("rsid_to_pmid.py")
                        if not (litvar or snpedia):
                            expected.append(ELINK)
                        if metadata:
                            scripts.append("pmid_metadata.py")
                            expected.append(EFETCH)
                        if fulltext:
                            scripts.append("pmc_fulltext.py")
                            if not metadata:
                                expected.append(CONVERT)
                            expected.append(DOWNLOAD)
                    self.check_attempts(expected, scripts)
                    outcomes = webapp._get(worker.job_id)["phase_outcomes"]
                    for phase, script in webapp.LIT_SCRIPTS.items():
                        self.assertEqual(outcomes[phase][0], "done" if script in scripts else "skipped",
                                         worker.log_path.read_text() if scripts else "")

    def test_opt_ins_with_network_blocked(self):
        for indexes in product((False, True), repeat=2):
            with self.subTest(indexes=indexes):
                self.indexes_present(*indexes)
                worker = self.upload(**dict.fromkeys(FIELDS, "true"))
                self.run_literature(worker)
                # Failed metadata cannot supply a verified PMCID, so the opted-in
                # full-text stage independently attempts the ID converter.
                if any(indexes):
                    self.check_attempts([EFETCH, CONVERT], list(webapp.LIT_SCRIPTS.values()))
                else:
                    self.check_attempts([ELINK], ["rsid_to_pmid.py"])

    def test_stale_count_cannot_send_unverified_ids_after_restart(self):
        worker = self.upload(**dict.fromkeys(FIELDS, "true"))
        with closing(sqlite3.connect(worker.directory / "result.sqlite")) as db, db:
            db.execute("UPDATE variants SET rsid_status='unverified', submitted_id=rsid")
        # A stale positive count can start the local reader. It must not issue HTTP.
        self.run_literature(worker)
        self.check_attempts([], ["rsid_to_pmid.py"])

    def test_no_hits_never_fall_back_to_remote(self):
        self.indexes_present(False, True, hit=False)
        worker = self.upload(**dict.fromkeys(FIELDS, "true"))
        self.run_literature(worker)
        self.check_attempts([], ["rsid_to_pmid.py"])
        self.assertEqual((worker.directory / "pmids.tsv").read_text(), "rsid\tpmid\tsource\nrs10\t\t\n")
        self.assertEqual(webapp._get(worker.job_id)["phase_outcomes"]["pmids"][0], "done")

    def test_legacy_or_damaged_records_go_local(self):
        worker = self.upload(**dict.fromkeys(FIELDS, "true"))
        path = worker.directory / "enrichment.json"
        saved = json.loads(path.read_text())
        conflicting = b'{"remote_dbsnp":false,' + path.read_bytes()[1:]
        for data in (conflicting, None, b"{", b"[]", b"\xff",
                     json.dumps(dict(saved, job_id="another")).encode(),
                     json.dumps(dict(saved, remote_fulltext="false")).encode(),
                     json.dumps(dict(saved, remote_metadata=1)).encode(),
                     json.dumps(dict(saved, unknown=True)).encode(),
                     json.dumps({"job_id": worker.job_id, "remote_dbsnp": True}).encode()):
            with self.subTest(data=data):
                path.unlink(missing_ok=True)
                if data is not None:
                    path.write_bytes(data)
                self.assertEqual(webapp.Enrichment.load(worker.directory), webapp.Enrichment(False, False, False))
                self.run_literature(worker)
                self.check_attempts([], [])

    def test_invalid_or_unrecordable_permissions_never_reach_the_worker(self):
        with patch.object(webapp._executor, "submit") as submit:
            files = {"file": ("sample.vcf", VCF)}
            response = self.client.post("/upload", files=files, data={"remote_dbsnp": "maybe"})
            self.assertEqual(response.status_code, 422)
            with patch.object(webapp.Enrichment, "save", side_effect=OSError):
                response = self.client.post("/upload", files=files, data={"remote_dbsnp": "true"})
            self.assertEqual(response.status_code, 503)
            submit.assert_not_called()
        self.assertFalse(webapp._jobs)
        self.assertFalse(any(path.is_dir() for path in webapp.UPLOADS.iterdir()))
