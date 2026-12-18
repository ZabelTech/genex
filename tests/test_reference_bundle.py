"""Upload preflight and annotation with real indexed synthetic references."""
import asyncio
import os
import shutil
import sqlite3
import subprocess
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from fastapi.testclient import TestClient

import webapp
from mcp_server import config, tools
from tests.test_e2e_ingest import DBSNP_VCF, GRCH37_CHR1_LENGTH, INPUT_VCF, _build_dbsnp, _build_reference


UPLOAD_VCF = INPUT_VCF.replace("chr1,length=15>", f"chr1,length={GRCH37_CHR1_LENGTH}>")
CATALOG_VCF = DBSNP_VCF.replace("chr1,length=15>", f"chr1,length={GRCH37_CHR1_LENGTH}>")


class ReferenceBundleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = Path(cls.enterClassContext(tempfile.TemporaryDirectory()))
        _build_reference(cls.fixture / "GRCh37_chr.fa", chr1_length=GRCH37_CHR1_LENGTH)
        _build_dbsnp(cls.fixture / "dbsnp_GRCh37_chr.vcf", CATALOG_VCF)

    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.ref = self.root / "ref"
        shutil.copytree(self.fixture, self.ref)
        deployment = self.root / "deployment"
        deployment.mkdir()
        (deployment / "ref").symlink_to(self.ref, target_is_directory=True)
        self.uploads = self.root / "uploads"
        self.enterContext(patch.object(config, "SCRIPT_DIR", deployment))
        # Config resolves publication from SCRIPT_DIR too, as in the mounted app.
        (deployment / "uploads").symlink_to(self.uploads, target_is_directory=True)
        self.enterContext(patch.object(webapp, "UPLOADS", self.uploads))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.enterContext(patch.dict(os.environ, GENOME_DB="", GENOSCOPE_REQUIRE_AUTH="0",
                                     GENOSCOPE_KEEPAWAKE_URL="", FLY_APP_NAME=""))
        self.enterContext(patch.object(webapp._Upload, "enrich", return_value=""))
        self.pool = self.enterContext(ThreadPoolExecutor(max_workers=1))
        self.enterContext(patch.object(webapp, "_executor", self.pool))
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def upload(self, vcf: str) -> str:
        response = self.client.post("/upload", files={"file": ("synthetic.vcf", vcf)})
        self.assertEqual(response.status_code, 202, response.text)
        self.pool.submit(lambda: None).result(timeout=30)
        return response.json()["job_id"]

    def rejected(self, vcf: str, message: str):
        with patch.object(webapp._Upload, "annotate") as annotate:
            job = self.upload(vcf)
        annotate.assert_not_called()
        status = self.client.get(f"/status/{job}").json()
        self.assertEqual(status["state"], "error", status)
        self.assertIn(message, status["message"])
        self.assertEqual(status["downloads"], [])
        self.assertFalse((self.uploads / job / "result.sqlite").exists())
        self.assertIsNone(self.client.get("/current").json()["active_job_id"])

    def test_worker_passes_the_validated_bundle_and_retains_grch38_queries(self):
        # The script has its own complete default bundle, with different IDs.
        annotator = self.root / "script" / "annotate_vcf.sh"
        annotator.parent.mkdir()
        shutil.copy(webapp.ANNOTATE, annotator)
        fallback = annotator.parent / "ref"
        shutil.copytree(self.fixture, fallback)
        (fallback / "dbsnp_GRCh37_chr.vcf.gz").unlink()
        (fallback / "dbsnp_GRCh37_chr.vcf.gz.tbi").unlink()
        _build_dbsnp(fallback / "dbsnp_GRCh37_chr.vcf", CATALOG_VCF.replace("rs1801133", "rs99"))
        with patch.object(webapp, "ANNOTATE", annotator):
            job = self.upload(UPLOAD_VCF)
        status = self.client.get(f"/status/{job}").json()
        self.assertEqual(status["state"], "done", status)
        self.assertEqual(self.client.get("/current").json()["active_job_id"], job)
        log = (self.uploads / job / "run.log").read_text()
        self.assertIn(f"Ref    : {self.ref / 'GRCh37_chr.fa.gz'}", log)
        self.assertIn(f"dbSNP  : {self.ref / 'dbsnp_GRCh37_chr.vcf.gz'}", log)
        with closing(sqlite3.connect(self.uploads / job / "result.sqlite")) as db:
            meta = dict(db.execute("SELECT key, value FROM meta"))
            self.assertEqual((meta["build"], meta["chr_style"]), ("GRCh37", "chr"))
            self.assertEqual(db.execute("SELECT rsid FROM variants WHERE chrom='chr1'").fetchone(),
                             ("rs1801133",))
        chain = self.root / "synthetic.chain"
        chain.write_text("chain 1 chr1 249250621 + 100 110 chr1 249250621 + 0 10 1\n10\n\n")
        with patch.dict(os.environ, LIFTOVER_CHAIN=str(chain)):
            result = asyncio.run(tools.query_variant(chrom="1", pos=110, build="GRCh38"))
        self.assertEqual([(v.pos, v.rsid) for v in result.variants], [(10, "rs1801133")])

    def test_missing_indexes_fail_health_and_upload_preflight(self):
        self.assertTrue(self.client.get("/health").json()["dbsnp_ready"])
        for name in ("GRCh37_chr.fa.gz.fai", "GRCh37_chr.fa.gz.gzi", "dbsnp_GRCh37_chr.vcf.gz.tbi"):
            with self.subTest(name=name):
                index = self.ref / name
                moved = index.rename(index.with_suffix(".offline"))
                try:
                    self.assertFalse(self.client.get("/health").json()["dbsnp_ready"])
                    self.rejected(UPLOAD_VCF, name)
                finally:
                    moved.rename(index)
        index = self.ref / "dbsnp_GRCh37_chr.vcf.gz.tbi"
        index.unlink()
        subprocess.run(["bcftools", "index", str(index.with_suffix(""))], check=True)
        self.assertTrue(self.client.get("/health").json()["dbsnp_ready"])

    def test_upload_rejects_unsupported_and_mixed_chromosome_names_before_annotation(self):
        grch37_length = str(GRCH37_CHR1_LENGTH)
        _build_dbsnp(self.ref / "dbsnp_GRCh38_chr.vcf", CATALOG_VCF.replace(grch37_length, "248956422"))
        _build_dbsnp(self.ref / "dbsnp_GRCh37_nochr.vcf", CATALOG_VCF.replace("chr", ""))
        for vcf, message in (
            (UPLOAD_VCF.replace(grch37_length, "248956422"), "GRCh37 with chr-prefixed chromosomes"),
            (UPLOAD_VCF.replace("chr", ""), "GRCh37 with chr-prefixed chromosomes"),
            (UPLOAD_VCF.replace("ID=chr3", "ID=3").replace("\nchr3\t", "\n3\t"), "mixed"),
            (UPLOAD_VCF.replace("\nchr3\t", "\n3\t"), "not declared"),
            (UPLOAD_VCF.replace("chr3,length=12", "chr3,length=13"), "chr3"),
        ):
            with self.subTest(message=message):
                self.rejected(vcf, message)

    def test_mismatch_in_selected_bundle_is_not_rescued_by_alternate_cache(self):
        catalog = self.ref / "dbsnp_GRCh37_chr.vcf.gz"
        catalog.rename(self.ref / "alternate.vcf.gz")
        index = catalog.with_suffix(".gz.tbi")
        index.rename(self.ref / "alternate.vcf.gz.tbi")
        _build_dbsnp(catalog.with_suffix(""), CATALOG_VCF.replace("249250621", "248956422"))
        self.assertFalse(self.client.get("/health").json()["dbsnp_ready"])
        self.rejected(UPLOAD_VCF, "dbSNP")

    def test_wrong_fasta_length_rejected_by_worker_and_shell(self):
        wrong = _build_reference(self.ref / "GRCh37_chr.fa")
        source = self.root / "input.vcf"
        source.write_text(UPLOAD_VCF)
        result = subprocess.run(["bash", str(webapp.ANNOTATE), str(source), "", str(wrong),
                                 str(self.ref / "dbsnp_GRCh37_chr.vcf.gz")],
                                capture_output=True, text=True, timeout=30)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("reference length mismatch", result.stderr)
        self.assertNotIn("=== Stage 1", result.stdout)
        self.assertFalse(self.client.get("/health").json()["dbsnp_ready"])
        self.rejected(UPLOAD_VCF, "FASTA")
