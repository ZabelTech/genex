"""Outbound attempts made by the actual worker children.

rsIDs and PMIDs reveal which variants a person carries. An upload keeps them on this server.
"""
from concurrent.futures import Future
from contextlib import closing
from itertools import product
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
# before it can launch a downloader, and deny all HTTP requests and sockets.
CHILD_GUARD = r'''
import os, sys
from pathlib import Path

script = Path(sys.argv[0]).name
def record(event):
    with open(os.environ["ATTEMPTS"], "a") as out:
        print(script, event, file=out)

def guard(event, args):
    if event == "urllib.Request":
        record(args[0])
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
'''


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
            ATTEMPTS=str(self.trace), NCBI_API_KEY="", NCBI_EMAIL=""))
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def upload(self):
        with patch.object(webapp._executor, "submit", return_value=Future()):
            response = self.client.post("/upload", files={"file": ("sample.vcf", VCF)})
        self.assertEqual(response.status_code, 202, response.text)
        directory = webapp._job_dir(response.json()["job_id"])
        with closing(sqlite3.connect(directory / "result.sqlite")) as db, db:
            db.executescript(webapp.DDL + CATALOG_META)
            db.execute("INSERT INTO meta VALUES ('published_ns','pending')")
            db.execute("INSERT INTO variants (chrom,pos,ref,alt,rsid,rsid_status) "
                       "VALUES ('1',100,'A','G','rs10','matched')")
        # Start at the enrichment boundary, without the real annotation.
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

    def check_local(self, started):
        lines = self.trace.read_text().splitlines()
        self.assertEqual([line for line in lines if not line.endswith(" started")], [])
        self.assertEqual([line.split()[0] for line in lines], started)

    def check_outcome(self, worker, expected):
        self.assertEqual(webapp._get(worker.job_id)["phase_outcomes"]["pmids"][0], expected)
        self.assertEqual((worker.directory / "pmids.tsv").exists(), expected == "done")

    def test_every_index_combination_stays_on_this_server(self):
        for indexes in product((False, True), repeat=2):
            with self.subTest(indexes=indexes):
                self.indexes_present(*indexes)
                worker = self.upload()
                self.run_literature(worker)
                self.check_local(["rsid_to_pmid.py"] if any(indexes) else [])
                self.check_outcome(worker, "done" if any(indexes) else "skipped")

    def test_missing_sites_cannot_start_a_download(self):
        worker = self.upload()
        worker.enrich(1)
        self.check_local(["prepare_catalogs.py", "build_prs_precomputed.py",
                          "build_allele_freq.py", "build_genome_summary.py"])
        self.assertIn("prepare_catalogs.py --skip-sites", worker.log_path.read_text())

    def test_unverified_ids_are_not_looked_up(self):
        """An ID that only the file claims can name another variant. Its papers would be wrong."""
        self.indexes_present(True, True)
        worker = self.upload()
        with closing(sqlite3.connect(worker.directory / "result.sqlite")) as db, db:
            db.execute("UPDATE variants SET rsid_status='unverified', submitted_id=rsid")
        # The count of confirmed IDs can be stale, so the reader must check each one.
        self.run_literature(worker)
        self.check_local(["rsid_to_pmid.py"])
        self.check_outcome(worker, "skipped")

    def test_no_hits_never_fall_back_to_remote(self):
        self.indexes_present(False, True, hit=False)
        worker = self.upload()
        self.run_literature(worker)
        self.check_local(["rsid_to_pmid.py"])
        self.check_outcome(worker, "done")
        self.assertEqual((worker.directory / "pmids.tsv").read_text(), "rsid\tpmid\tsource\nrs10\t\t\n")

    def test_fields_of_the_former_checkboxes_are_refused(self):
        """A page opened before an update can still request remote lookups. Accepting
        the file without them would drop that request without telling anybody."""
        with patch.object(webapp._executor, "submit") as submit:
            for field in ("remote_dbsnp", "remote_metadata", "remote_fulltext"):
                with self.subTest(field=field):
                    response = self.client.post("/upload", files={"file": ("sample.vcf", VCF)},
                                                data={field: "on"})
                    self.assertEqual(response.status_code, 400)
            submit.assert_not_called()
        self.assertFalse(webapp._jobs)
        self.assertFalse(any(path.is_dir() for path in webapp.UPLOADS.iterdir()))
