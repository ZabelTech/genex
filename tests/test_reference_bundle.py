"""Upload preflight and annotation with real indexed synthetic references."""
import asyncio
import gzip
import json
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
from rsid_to_pmid import read_rsids_sqlite
from tests.test_active_publication import in_child
from tests.test_e2e_ingest import DBSNP_VCF, GRCH37_CHR1_LENGTH, INPUT_VCF, _build_dbsnp, _build_reference


UPLOAD_VCF = INPUT_VCF.replace("chr1,length=15>", f"chr1,length={GRCH37_CHR1_LENGTH}>")
CATALOG_VCF = DBSNP_VCF.replace("chr1,length=15>", f"chr1,length={GRCH37_CHR1_LENGTH}>")
DECOY_VCF = UPLOAD_VCF.replace("##contig", "##contig=<ID=hs37d5,length=35477943>\n##contig", 1)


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
        self.real_enrich = webapp._Upload.enrich
        self.enrich = self.enterContext(patch.object(webapp._Upload, "enrich", return_value=""))
        self.pool = self.enterContext(ThreadPoolExecutor(max_workers=1))
        self.enterContext(patch.object(webapp, "_executor", self.pool))
        self.client = TestClient(webapp.app)
        self.addCleanup(self.client.close)

    def upload(self, vcf: str, *, bed: tuple[str, str | bytes] | None = None) -> str:
        files = {"file": ("synthetic.vcf", vcf)}
        if bed is not None:
            files["coverage"] = bed
        response = self.client.post("/upload", files=files)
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

    def test_pass_reference_mismatch_keeps_prior_publication(self):
        active = self.upload(UPLOAD_VCF)
        self.assertEqual(self.client.get("/current").json()["active_job_id"], active)
        generation = config.resolve_selection().generation
        self.enrich.reset_mock()

        # An upstream PASS and a valid second row cannot rescue an incompatible REF.
        faulty = self.upload(UPLOAD_VCF.replace("chr3\t5\t.\tA", "chr3\t5\t.\tC"))
        status = self.client.get(f"/status/{faulty}").json()
        self.assertEqual(status["state"], "error")
        self.assertEqual(status["phase"], "normalize")
        self.assertIn("reference allele mismatch", status["message"].lower())
        self.assertEqual(status["phases"][0]["status"], "failed")
        self.assertTrue(all(row["status"] == "pending" for row in status["phases"][1:]))
        self.assertNotIn("chr3:5", status["log_tail"])
        self.assertEqual(status["downloads"], [])
        self.enrich.assert_not_called()
        for key, (filename, _, _) in webapp._ARTIFACTS.items():
            self.assertFalse((self.uploads / faulty / filename).exists())
            self.assertEqual(self.client.get(f"/download/{faulty}/{key}").status_code, 404)
        self.assertEqual(self.client.get("/current").json()["active_job_id"], active)
        self.assertEqual(config.resolve_selection().generation, generation)

        # A fresh UI and MCP process must agree without the in-memory job registry.
        recovered = in_child("-c", """
import asyncio, json, sys
from pathlib import Path
import webapp
from mcp_server import config, tools
config.SCRIPT_DIR = Path(sys.argv[1])
webapp.UPLOADS = config.SCRIPT_DIR / "uploads"
selected = config.resolve_selection()
result = asyncio.run(tools.query_variant(chrom="3", pos=5))
status = json.loads(webapp.status(sys.argv[2]).body)
print(json.dumps([webapp.current()["active_job_id"], selected.job_id, selected.generation,
                  [v.ref for v in result.variants], status["state"], status["downloads"]]))
""", str(config.SCRIPT_DIR), faulty)
        self.assertEqual(json.loads(recovered), [active, active, generation, ["A"], "error", []])

    def test_zero_depth_upload_preserves_selection_and_public_score(self):
        import build_prs_models
        import build_prs_precomputed
        from mcp_server import prs_store
        from mcp_server.coverage import build_coverage_lookup, callable_status
        from tests.prs_oracle import observed_panel
        from tests.test_prs import _stamp_current

        prs = self.root / "prs.sqlite"
        self.enterContext(patch.dict(os.environ, PRS_DB=str(prs)))
        with closing(sqlite3.connect(prs)) as db, db:
            build_prs_models.create_schema(db)
            _stamp_current(db)
            db.execute("INSERT INTO prs_scores VALUES "
                       "('PGS1','Synthetic','EFO_X','beta',10,'GRCh37',NULL)")
            db.executemany("INSERT INTO prs_models VALUES ('PGS1','1',?,'C','T',1,0.25,'C')",
                           [(pos,) for pos in (*range(1, 10), 11)])
            db.execute("INSERT INTO prs_distributions VALUES "
                       "('PGS1','EUR',?,'synthetic',5)", (observed_panel([10, 15, 17, 18, 19]),))

        def verify_result(want_status, depth, supported, raw, percentile):
            call = asyncio.run(tools.query_variant(chrom="1", pos=1))
            self.assertEqual((call.status, call.region_mean_dp), (want_status, depth))
            result = asyncio.run(tools.polygenic_scores(population="EUR", min_coverage=0))
            factor, = result.factors
            self.assertEqual((factor.variants_used, factor.raw_score, factor.percentile),
                             (supported, raw, percentile))
            self.assertEqual(factor.rank_withheld_reason,
                             "insufficient_support" if percentile is None else None)

        for tail, want_status, depth, supported, raw, rank in (
                ("0", "no_coverage", 0, 8, 17, None),
                ("callable", "homozygous_reference", None, 9, 18.5, 80),
                ("callable\t0.01", "homozygous_reference", 0.01, 9, 18.5, 80),
                ("callable\t30", "homozygous_reference", 30, 9, 18.5, 80)):
            with self.subTest(tail=tail):
                bed = f"chr1\t0\t1\t{tail}\n1\t1\t9\t30\n"
                active = self.upload(UPLOAD_VCF, bed=("coverage.bed", bed))
                status = self.client.get(f"/status/{active}").json()
                self.assertEqual(status["state"], "done", status)
                self.assertEqual(self.client.get("/current").json()["active_job_id"], active)
                genome = self.uploads / active / "result.sqlite"
                self.assertEqual(build_prs_precomputed.main(
                    ["--genome", str(genome), "--prs", str(prs)]), 0)
                verify_result(want_status, depth, supported, raw, rank)
                with closing(sqlite3.connect(genome)) as db:
                    self.assertEqual(callable_status(db, [("chr1", 1)]), (want_status, depth))
                    self.assertEqual(build_coverage_lookup(db)("1", 1), want_status)

        def snapshot():
            with closing(sqlite3.connect(genome)) as db:
                return tuple(db.execute(f"SELECT * FROM {table} ORDER BY 1").fetchall()
                             for table in ("callable_regions", "callable_regions_meta",
                                           "prs_precomputed", "prs_precompute_meta"))

        previous = snapshot()
        selection = config.resolve_selection()
        revision = prs_store.current_revision()
        self.assertIsNotNone(revision)
        self.enrich.reset_mock()
        for filename, body in (
                ("coverage.bed", "chr1\t0\t1\tcallable\t0\nchr1\t1\t9\t30\n"),
                ("coverage.bed.gz", gzip.compress(
                    b"chr1\t1\t9\t30\nCHR1\t0\t1\tcallable\t-0e7\n"))):
            with self.subTest(filename=filename):
                failed = self.upload(UPLOAD_VCF, bed=(filename, body))
                status = self.client.get(f"/status/{failed}").json()
                self.assertEqual((status["state"], status["phase"]), ("error", "callable"))
                self.assertIn("supplied coverage track", status["message"])
                self.assertEqual(status["downloads"], [])
                for key in webapp._ARTIFACTS:
                    self.assertEqual(self.client.get(f"/download/{failed}/{key}").status_code, 404)
                self.assertEqual(self.client.get("/current").json()["active_job_id"], active)
                self.assertEqual(config.resolve_selection(), selection)
                self.assertEqual(prs_store.current_revision(), revision)
                self.assertEqual(snapshot(), previous)
                verify_result("homozygous_reference", 30, 9, 18.5, 80)
        self.enrich.assert_not_called()

    def test_valid_zero_new_ids_remains_a_warning(self):
        # The synthetic FASTA pads chr1 with Ns after position 15. Use 101
        # reference-matching sites outside the catalog to trigger the real exit 2.
        header = UPLOAD_VCF.split("\nchr3\t")[0] + "\n"
        rows = "".join(f"chr1\t{pos}\t.\tN\tA\t60\tPASS\t.\tGT:DP:GQ\t0/1:30:99\n"
                       for pos in range(16, 117))
        job = self.upload(header + rows)
        status = self.client.get(f"/status/{job}").json()
        self.assertEqual(status["state"], "done", status)
        self.assertIn("zero new rsIDs (exit 2)", status["message"])
        self.assertEqual(status["downloads"], ["sqlite", "vcf"])
        self.assertEqual(self.client.get("/current").json()["active_job_id"], job)
        self.enrich.assert_called_once_with(0)

    def test_wrong_site_submitted_id_cannot_be_a_public_match(self):
        header = UPLOAD_VCF.split("\nchr3\t")[0] + "\n"
        job = self.upload(header + "chr3\t6\trs1801133\tT\tG\t60\tPASS\t.\tGT:DP:GQ\t0/1:30:99\n")
        status = self.client.get(f"/status/{job}").json()
        self.assertEqual(status["state"], "done", status)
        result = asyncio.run(tools.query_variant(rsid="rs1801133"))
        self.assertEqual(getattr(result, "error_type", None), "not_found")
        call = asyncio.run(tools.query_variant(chrom="3", pos=6))
        self.assertIsNone(call.variants[0].rsid)
        self.assertEqual(call.variants[0].submitted_id, "rs1801133")
        self.assertEqual(call.variants[0].rsid_status, "unmatched")
        self.assertEqual(call.next, [])
        self.enrich.assert_called_once_with(0)

    def test_right_position_wrong_allele_does_not_match_even_with_catalog(self):
        catalog = self.root / "snpedia.db"
        with closing(sqlite3.connect(catalog)) as sn:
            sn.executescript("""
                CREATE TABLE snpedia_loci(rsid,chrom,pos,ref,alt);
                INSERT INTO snpedia_loci VALUES ('rs53576','3',5,'A','G');
            """)
        vcf = UPLOAD_VCF.split("\nchr1\t")[0] + "\n"
        with patch.dict(os.environ, SNPEDIA_DB=str(catalog)):
            job = self.upload(vcf.replace("5\t.\tA\tG", "5\trs53576\tA\tC"))
            self.assertEqual(self.client.get(f"/status/{job}").json()["state"], "done")
            self.assertEqual(asyncio.run(tools.query_variant(rsid="rs53576")).error_type, "not_found")
            row, = asyncio.run(tools.query_variant(chrom="3", pos=5)).variants
        self.assertEqual((row.submitted_id, row.rsid, row.rsid_status), ("rs53576", None, "unmatched"))
        self.enrich.assert_called_once_with(0)

    def test_submitted_id_cannot_start_a_paper_lookup(self):
        from tests.test_enrichment_policy import CHILD_GUARD

        # Run the real enrichment coordinator and log every child it starts.
        (self.root / "sitecustomize.py").write_text(CHILD_GUARD)
        trace = self.root / "attempts"
        missing = self.root / "absent"
        # Papers exist for the submitted ID, but this site carries another variant.
        index = self.root / "litvar.db"
        with closing(sqlite3.connect(index)) as db, db:
            db.execute("CREATE TABLE rsid2pmid(rsid TEXT,pmid TEXT)")
            db.execute("INSERT INTO rsid2pmid VALUES ('rs1801133','123')")
        header = UPLOAD_VCF.split("\nchr3\t")[0] + "\n"
        vcf = header + "chr3\t6\trs1801133\tT\tG\t60\tPASS\t.\tGT:DP:GQ\t0/1:30:99\n"
        with (patch.dict(os.environ, ATTEMPTS=str(trace),
                         PYTHONPATH=os.pathsep.join((str(self.root), str(webapp.SCRIPT_DIR))),
                         SNPEDIA_DB=str(missing), ALLELE_FREQ_SITES=str(missing), PRS_DB=str(missing)),
              patch.object(webapp, "LITVAR_DB", index), patch.object(webapp, "SNPEDIA_DB", missing),
              patch.object(webapp._Upload, "enrich", self.real_enrich)):
            job = self.upload(vcf)
        status = self.client.get(f"/status/{job}").json()
        self.assertEqual(status["state"], "done", status)
        self.assertEqual(read_rsids_sqlite(str(self.uploads / job / "result.sqlite")), [])
        self.assertIn("build_genome_summary.py started", trace.read_text())
        self.assertEqual([line for line in trace.read_text().splitlines()
                          if not line.endswith(" started")], [])
        self.assertNotIn("rsid_to_pmid.py", trace.read_text())
        self.assertFalse((self.uploads / job / "pmids.tsv").exists())

    def test_split_ids_and_allele_specific_matches_in_downloads_and_joins(self):
        # The same merged dbSNP ID names two valid placements. An additional
        # site-specific ID is available only through the catalog, never the input.
        catalog = self.ref / "dbsnp_GRCh37_chr.vcf.gz"
        catalog.unlink()
        catalog.with_suffix(".gz.tbi").unlink()
        records = CATALOG_VCF.replace("rs53576\tA\tG", "rs53576;rs777\tA\tT,G")
        records = records.replace("rs1801133", "rs53576")
        _build_dbsnp(catalog.with_suffix(""), records)
        vcf = UPLOAD_VCF.replace("chr3\t5\t.\tA\tG", "chr3\t5\trs1801133;raw%3B\tA\tG,C")
        vcf = vcf.replace("0/1:30:99", "1/2:30:99").replace("chr1\t10\t.", "chr1\t10\trs999")
        job = self.upload(vcf)
        status = self.client.get(f"/status/{job}").json()
        self.assertEqual(status["state"], "done", status)
        self.enrich.assert_called_once_with(2)
        db_path = self.uploads / job / "result.sqlite"
        self.assertEqual(set(read_rsids_sqlite(str(db_path))), {"rs53576", "rs777"})
        with closing(sqlite3.connect(db_path)) as db:
            meta = dict(db.execute("SELECT key,value FROM meta"))
        self.assertEqual(meta["variants_with_rsid"], "2")
        self.assertEqual(meta["rsid_source"], "dbSNP")
        self.assertRegex(meta["rsid_bundle"], "^[0-9a-f]{64}$")
        data = gzip.decompress(self.client.get(f"/download/{job}/vcf").content).decode()
        self.assertIn("##GenoscopeDbSnpBundle=" + meta["rsid_bundle"], data)
        self.assertIn("GENOSCOPE_ID=rs1801133%3Braw%253B", data)
        self.assertIn("chr3\t5\t.\tA\tC", data)
        matches = asyncio.run(tools.query_variant(rsid="RS53576"))
        self.assertEqual({(v.chrom, v.alt) for v in matches.variants}, {("chr3", "G"), ("chr1", "A")})
        alias = asyncio.run(tools.query_variant(rsid="777"))
        self.assertEqual([(v.rsid, v.alt) for v in alias.variants], [("rs53576", "G")])
        split = asyncio.run(tools.query_variant(chrom="3", pos=5))
        self.assertEqual({(v.alt, v.rsid, v.rsid_status) for v in split.variants},
                         {("G", "rs53576", "matched"), ("C", None, "unmatched")})
        for row in split.variants:
            self.assertEqual(row.submitted_id, "rs1801133;raw%3B")
            self.assertEqual((row.rsid_source, row.rsid_bundle), ("dbSNP", meta["rsid_bundle"]))
        self.assertEqual(asyncio.run(tools.query_variant(rsid="rs999")).error_type, "not_found")
        self.assertEqual(asyncio.run(tools.genome_summary()).variants.no_rsid, 1)

    def test_reserved_provenance_fields_cannot_spoof_annotation(self):
        for definition in ("##GenoscopeDbSnpBundle=" + "a" * 64,
                           '##INFO=<ID=GENOSCOPE_ID,Number=1,Type=String,Description="forged">'):
            with self.subTest(definition=definition):
                job = self.upload(UPLOAD_VCF.replace("#CHROM", definition + "\n#CHROM"))
                self.assertEqual(self.client.get(f"/status/{job}").json()["state"], "error")
        self.enrich.assert_not_called()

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

    def test_health_starts_no_program_and_reports_a_damaged_cache(self):
        """Anyone may ask /health. A process per request would let them load the machine."""
        catalog = self.ref / "dbsnp_GRCh37_chr.vcf.gz"
        whole = catalog.read_bytes()
        with patch.object(subprocess, "Popen", side_effect=AssertionError("started a program")):
            self.assertTrue(self.client.get("/health").json()["dbsnp_ready"])
            for name, data in (("cut short", whole[:40]), ("damaged", whole[:18] + b"\xff" * 60),
                               ("not compressed", gzip.decompress(whole)),
                               ("not text", gzip.compress(b"##\xff\n")), ("empty", b"")):
                with self.subTest(name):
                    catalog.write_bytes(data)
                    self.assertFalse(self.client.get("/health").json()["dbsnp_ready"])
        self.rejected(UPLOAD_VCF, "dbSNP")

    def test_cache_built_by_setup_is_accepted(self):
        """NCBI declares no contigs, so the real cache names them without a length. Every
        upload failed on that while the other fixtures here declared one."""
        repo = self.root / "repo"
        repo.mkdir()
        shutil.copy(webapp.SCRIPT_DIR / "setup.sh", repo)
        (repo / "ref").symlink_to(self.ref, target_is_directory=True)
        for name in ("dbsnp_GRCh37_chr.vcf.gz", "dbsnp_GRCh37_chr.vcf.gz.tbi"):
            (self.ref / name).unlink()
        for name in ("1000G_phase3_sites_GRCh37_chr.vcf.gz", "1000G_phase3_sites_GRCh37_chr.vcf.gz.tbi"):
            (self.ref / name).touch()
        raw = self.ref / "dbsnp_GRCh37_chr.raw.vcf"
        raw.write_text("##fileformat=VCFv4.2\n##source=dbSNP\n##reference=GRCh37.p13\n"
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                       "NC_000001.10\t10\trs1801133\tG\tA\t.\t.\t.\n"
                       "NC_000003.11\t5\trs53576\tA\tG\t.\t.\t.\n"
                       "NW_003871055.3\t7\trs99\tC\tT\t.\t.\t.\n")
        subprocess.run(["bgzip", str(raw)], check=True)
        subprocess.run(["tabix", "-p", "vcf", f"{raw}.gz"], check=True)
        # The raw file is complete, so nothing may reach the network.
        curl = self.root / "bin" / "curl"
        curl.parent.mkdir()
        curl.write_text("#!/bin/sh\nexit 1\n")
        curl.chmod(0o755)
        subprocess.run(["bash", str(repo / "setup.sh")], check=True, capture_output=True, timeout=60,
                       env=os.environ | {"PATH": f"{curl.parent}:{os.environ['PATH']}"})
        header = subprocess.run(["bcftools", "view", "-h", str(self.ref / "dbsnp_GRCh37_chr.vcf.gz")],
                                check=True, capture_output=True, text=True).stdout
        self.assertIn("##contig=<ID=chr1>\n", header)

        self.assertTrue(self.client.get("/health").json()["dbsnp_ready"])
        job = self.upload(UPLOAD_VCF)
        status = self.client.get(f"/status/{job}").json()
        self.assertEqual(status["state"], "done", status)
        with closing(sqlite3.connect(self.uploads / job / "result.sqlite")) as db:
            self.assertEqual(db.execute("SELECT chrom, rsid FROM variants ORDER BY chrom").fetchall(),
                             [("chr1", "rs1801133"), ("chr3", "rs53576")])

    def test_cache_without_lengths_must_name_its_build(self):
        """A GRCh38 catalog under this name would give positions the wrong rsIDs."""
        records = CATALOG_VCF.replace(f",length={GRCH37_CHR1_LENGTH}", "")
        for reference, ready in (("", False), ("##reference=GRCh38.p14\n", False),
                                 ("##reference=GRCh37.p13\n", True)):
            with self.subTest(reference):
                (self.ref / "dbsnp_GRCh37_chr.vcf.gz.tbi").unlink()
                _build_dbsnp(self.ref / "dbsnp_GRCh37_chr.vcf",
                             records.replace("##contig", reference + "##contig", 1))
                self.assertIs(self.client.get("/health").json()["dbsnp_ready"], ready)

    def test_unused_contig_outside_the_reference_is_accepted(self):
        """Callers declare every contig of their own reference, so a decoy without
        variants says nothing against the file."""
        job = self.upload(DECOY_VCF)
        self.assertEqual(self.client.get(f"/status/{job}").json()["state"], "done")

    def test_upload_rejects_unsupported_and_mixed_chromosome_names_before_annotation(self):
        grch37_length = str(GRCH37_CHR1_LENGTH)
        _build_dbsnp(self.ref / "dbsnp_GRCh38_chr.vcf", CATALOG_VCF.replace(grch37_length, "248956422"))
        _build_dbsnp(self.ref / "dbsnp_GRCh37_nochr.vcf", CATALOG_VCF.replace("chr", ""))
        for vcf, message in (
            (UPLOAD_VCF.replace(grch37_length, "248956422"), "GRCh37 with chr-prefixed chromosomes"),
            (UPLOAD_VCF.replace("chr", ""), "GRCh37 with chr-prefixed chromosomes"),
            (UPLOAD_VCF.replace("ID=chr3", "ID=3").replace("\nchr3\t", "\n3\t"), "mixed"),
            (UPLOAD_VCF.replace("\nchr3\t", "\n3\t"), "not declared"),
            (DECOY_VCF.replace("\nchr3\t", "\nhs37d5\t"), "hs37d5 is absent"),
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
