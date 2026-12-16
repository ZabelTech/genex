"""Synthetic web worker, publication, and genotype regression cases.

    python -m unittest tests.test_review_ingest
"""
import asyncio
import io
import json
import os
import shutil
import sqlite3
import subprocess
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import build_callable_regions
import estimate_callable_regions
import webapp
from mcp_server import config, pgx, tools


VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=249250621>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FILTER=<ID=LowQual,Description="Low quality">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE
chr1\t100\trs10\tA\tG\t100\tPASS\t.\tGT:DP\t1/1:30
chr1\t200\t.\tA\tT\t5\tLowQual\t.\tGT:DP\t0/1:30
chr1\t300\trs30\tA\tT\t50\tPASS\t.\tGT:DP\t0/1:30
"""


class IngestReview(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.enterContext(patch.dict(os.environ, GENOSCOPE_USAGE_LOG="off"))
        os.environ.pop("GENOME_DB", None)
        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.object(webapp, "UPLOADS", self.root / "uploads"))
        self.enterContext(patch.object(webapp, "_jobs", {}))
        self.raw = self.root / "input.vcf"
        self.raw.write_text(VCF)
        self.db = self.root / "test.sqlite"
        self.header = [s for s in VCF.splitlines() if s.startswith("#")]

    def build_pass(self):
        if not shutil.which("bcftools"):
            self.skipTest("bcftools required")
        filtered = self.root / "pass.vcf"
        subprocess.run(["bcftools", "view", "-f", "PASS", "-o", str(filtered),
                        str(self.raw)], check=True)
        self.assertEqual(webapp.parse_to_sqlite(filtered, self.db, {}), (2, 2))
        os.environ["GENOME_DB"] = str(self.db)

    def test_r08_mixed_contig_styles_cannot_reverse_a_call(self):
        self.build_pass()
        bed = self.root / "coverage.bed"
        bed.write_text("1\t0\t500\tcallable\n")
        build_callable_regions.build(bed, self.db)
        for chrom in ("chr1", "1"):
            with self.subTest(chrom=chrom):
                result = asyncio.run(tools.query_variant(chrom=chrom, pos=100))
                self.assertEqual(result.status, "variant")
                self.assertEqual(result.variants[0].gt, "1/1")

    def test_r01_filtered_and_interpolated_sites_are_not_measured(self):
        self.build_pass()
        self.assertEqual(estimate_callable_regions.main(
            [str(self.raw), "--genome", str(self.db)]), 0)
        with closing(config.connect_ro("genome")) as conn:
            ctx = pgx._Ctx(conn, SimpleNamespace(pos_index={}))
            for pos in (200, 201):
                with self.subTest(pos=pos, tool="query_variant"):
                    result = asyncio.run(tools.query_variant(chrom="chr1", pos=pos))
                    self.assertNotEqual(getattr(result, "status", None),
                                        "homozygous_reference")
                with self.subTest(pos=pos, tool="pgx"):
                    site = {"chrom": "1", "pos37": pos, "ref37": "A"}
                    self.assertNotEqual(pgx.resolve_site(ctx, site).call, "measured")

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools required")
    def test_r17_parser_refuses_concatenated_samples(self):
        self.raw.write_text(VCF.replace("\tSAMPLE\n", "\tSAMPLE1\tSAMPLE2\n")
                            .replace(":30\n", ":30\t0/1:22\n"))
        with self.assertRaisesRegex((ValueError, RuntimeError), "(?i)sample"):
            webapp.parse_to_sqlite(self.raw, self.db, {})

    def test_r17_zero_or_multiple_samples_never_start_annotation(self):
        for count in (0, 2):
            job = f"samples-{count}"
            webapp._job_dir(job).mkdir(parents=True)
            columns = self.header[-1].split("\t")[:8]
            if count:
                columns.extend(["FORMAT", "SAMPLE1", "SAMPLE2"])
            header = [*self.header[:-1], "\t".join(columns)]
            with self.subTest(count=count), patch.object(webapp, "_header_lines", return_value=header), \
                    patch.object(webapp, "dbsnp_ready", return_value=True), \
                    patch.object(webapp.subprocess, "Popen") as start:
                webapp._run_job_body(job, self.raw)
                self.assertEqual(webapp._get(job)["state"], "error")
                self.assertIn("one VCF sample", webapp._get(job)["message"])
                with self.assertRaisesRegex(ValueError, "one VCF sample"):
                    webapp.parse_to_sqlite(self.raw, self.db, {})
                start.assert_not_called()

    def _old_upload(self, job, *, total=1, created="2025-01-01T10:00:00+00:00"):
        directory = webapp._job_dir(job)
        directory.mkdir(parents=True)
        path = webapp._result_db(directory)
        with closing(sqlite3.connect(path)) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO variants (chrom,pos,ref,alt) VALUES ('1',100,'G','T')")
            db.executemany("INSERT INTO meta VALUES (?,?)", [
                ("created_utc", created), ("total_variants", str(total)),
                ("pipeline_exit_code", "0")])
        return path

    def test_r02_failed_parse_must_not_publish_and_recover_as_done(self):
        job = "bad"
        directory = webapp._job_dir(job)
        directory.mkdir(parents=True)
        (directory / "run.log").write_text("parse failed\n")
        result = webapp._result_db(directory)
        proc = SimpleNamespace(stdout=io.StringIO(""), wait=lambda: 1)
        with patch.object(webapp, "_header_lines", return_value=self.header), \
             patch.object(webapp.subprocess, "Popen", return_value=proc):
            with self.assertRaisesRegex(RuntimeError, "query failed"):
                webapp.parse_to_sqlite(self.raw, result, {})
        with self.subTest(path="MCP"):
            self.assertIsNone(config.genome_db_path())
        webapp._recover_jobs_from_disk()
        state = json.loads(webapp.status(job).body)
        with self.subTest(path="status"):
            self.assertEqual(state["state"], "error")
        with self.subTest(path="downloads"):
            self.assertFalse(state["downloads"])
            self.assertFalse(webapp._is_done(job))

    def test_r02_failed_rebuild_preserves_previous_result(self):
        old = self._old_upload("existing")
        before = old.read_bytes()
        proc = SimpleNamespace(stdout=io.StringIO(""), wait=lambda: 1)
        with patch.object(webapp, "_header_lines", return_value=self.header), \
                patch.object(webapp.subprocess, "Popen", return_value=proc):
            with self.assertRaisesRegex(RuntimeError, "query failed"):
                webapp.parse_to_sqlite(self.raw, old, {})
        self.assertEqual(old.read_bytes(), before)
        self.assertEqual(config.genome_db_path(), str(old))

    def test_r02_malformed_query_record_reaps_child(self):
        proc = Mock(stdout=io.StringIO("invalid row\n"))
        with patch.object(webapp, "_header_lines", return_value=self.header), \
                patch.object(webapp.subprocess, "Popen", return_value=proc):
            with self.assertRaises(ValueError):
                webapp.parse_to_sqlite(self.raw, self.db, {})
        self.assertTrue(proc.stdout.closed)
        proc.kill.assert_called_once()
        proc.wait.assert_called_once()
        self.assertFalse(self.db.exists())

    def test_r02_legacy_recovery_checks_metadata_and_counts(self):
        old = self._old_upload("older")
        good = self._old_upload("good", created="2025-02-01T10:00:00Z")
        self._old_upload("partial", total=2, created="2025-03-01T10:00:00Z")
        bad = self._old_upload("broken")
        bad.write_bytes(b"not sqlite")
        old.touch()  # a cache refresh is no reason to switch the active genome
        self.assertEqual(config.genome_db_path(), str(good))
        webapp._recover_jobs_from_disk()
        self.assertTrue(webapp._is_done("older"))
        self.assertTrue(webapp._is_done("good"))
        for job in ("partial", "broken"):
            self.assertEqual(webapp._get(job)["state"], "error")
            with self.assertRaises(webapp.HTTPException):
                webapp.download(job, "sqlite")

    def test_r02_exclusive_lock_never_switches_to_a_different_genome(self):
        self._old_upload("older")
        latest = self._old_upload("latest", created="2025-02-01T10:00:00Z")
        self.assertEqual(config.genome_db_path(), str(latest))
        with closing(sqlite3.connect(latest)) as writer:
            writer.execute("BEGIN EXCLUSIVE")
            latest.touch()  # force a cache miss during a background write
            self.assertIsNone(config.genome_db_path())
            webapp._recover_jobs_from_disk()
            self.assertIsNone(webapp._get("latest"))
            with self.assertRaises(webapp.HTTPException) as error:
                webapp.status("latest")
            self.assertEqual(error.exception.status_code, 503)
        self.assertEqual(config.genome_db_path(), str(latest))
        self.assertEqual(json.loads(webapp.status("latest").body)["state"], "done")

    def _run_worker(self, job, *, bed, outcome):
        directory = webapp._job_dir(job)
        directory.mkdir(parents=True)
        if bed:
            (directory / "callable.bed").touch()
        (directory / "input.rsid.vcf.gz").touch()
        commands = [
            SimpleNamespace(stdout=io.StringIO(""), wait=lambda: 0),
            SimpleNamespace(stdout=io.StringIO("chr1\t100\trs10\tA\tG\t100\tPASS\t.\t1/1\t30\n"),
                            wait=lambda: 0)]
        observed = []

        def step(job_id, phase, log_path, job_dir, log, script, *args):
            if phase == "callable":
                observed.append((config.genome_db_path(), args))
                return outcome
            return "skipped"

        with patch.object(webapp, "_header_lines", return_value=self.header), \
                patch.object(webapp, "dbsnp_ready", return_value=True), \
                patch.object(webapp.subprocess, "Popen", side_effect=commands), \
                patch.object(webapp, "_safe_step", side_effect=step), \
                patch.object(webapp, "_run_literature", return_value=""):
            webapp._run_job_body(job, self.raw)
        self.assertEqual(len(observed), 1)
        if bed:
            args = observed[0][1]
            self.assertEqual(args[args.index("--vcf") + 1], self.raw.name)
        return observed[0][0]

    def test_r02_only_publish_after_required_steps_and_recover_in_order(self):
        old = self._old_upload("old")
        self.assertEqual(self._run_worker("new", bed=False, outcome="skipped"), str(old))
        path = webapp._result_db(webapp._job_dir("new"))
        self.assertEqual(config.genome_db_path(), str(path))
        self.assertEqual(self._run_worker("latest", bed=True, outcome="done"), str(path))
        latest = webapp._result_db(webapp._job_dir("latest"))
        path.touch()
        (path.parent / "prs_refresh.log").touch()
        webapp._jobs.clear()
        webapp._recover_jobs_from_disk()
        self.assertEqual(config.genome_db_path(), str(latest))
        self.assertEqual(webapp.current()["job_id"], "latest")
        self.assertEqual(json.loads(webapp.status("latest").body)["state"], "done")
        self.assertEqual(webapp.download("latest", "sqlite").path, str(latest))
        uploading = webapp._job_dir("uploading")
        uploading.mkdir()
        (uploading / "input.vcf.gz").touch()
        os.utime(uploading / "input.vcf.gz", (2_000_000_000, 2_000_000_000))
        self.assertEqual(webapp.current()["job_id"], "uploading")
        self.assertEqual(config.genome_db_path(), str(latest))

    def test_r02_coverage_failure_keeps_previous_genome_even_after_restart(self):
        old = self._old_upload("old")
        for bed, outcome in ((False, "failed"), (True, "skipped"), (True, "failed")):
            job = f"{bed}-{outcome}"
            self.assertEqual(self._run_worker(job, bed=bed, outcome=outcome), str(old))
            self.assertEqual(webapp._get(job)["state"], "error")
            webapp._jobs.clear()
            self.assertEqual(json.loads(webapp.status(job).body)["state"], "error")
            webapp._recover_jobs_from_disk()
            self.assertFalse(webapp._is_done(job))
            self.assertEqual(config.genome_db_path(), str(old))

    def test_r14_zero_annotated_ids_still_harvests_by_position(self):
        genome = self._old_upload("unannotated")  # chr 1, pos 100, G>T, NULL rsid
        loci = self.root / "loci.db"
        index = self.root / "mapping.db"
        os.environ["SNPEDIA_DB"] = str(loci)
        with closing(sqlite3.connect(index)) as db:
            db.executescript("""CREATE TABLE rsid2pmid(rsid TEXT,pmid TEXT);
                INSERT INTO rsid2pmid VALUES ('rs123','900');""")
        self.enterContext(patch.object(webapp, "LITVAR_DB", index))
        self.enterContext(patch.object(webapp, "SNPEDIA_DB", self.root / "missing"))
        args = ("unannotated", genome.parent, genome.parent / "run.log", lambda *_: None, 0)
        with patch.object(webapp, "_safe_step") as run:
            webapp._run_literature(*args)
            run.assert_not_called()
        with closing(sqlite3.connect(loci)) as db:
            db.executescript("""CREATE TABLE snpedia_loci(rsid,chrom,pos,ref,alt);
                INSERT INTO snpedia_loci VALUES ('rs123','chr1',100,'G','T');""")
        real_step = webapp._safe_step

        def offline(job, phase, *params):
            if phase != "pmids":
                return "skipped"
            self.assertIn("--local-db", params)
            return real_step(job, phase, *params)

        with patch.object(webapp, "_safe_step", side_effect=offline):
            webapp._run_literature(*args)
        self.assertIn("rs123\t900\t", (genome.parent / "pmids.tsv").read_text())

    def test_r14_loci_catalog_is_optional_in_dbsnp_fallback(self):
        loci = self.root / "snpedia.db"
        os.environ["SNPEDIA_DB"] = str(loci)
        with patch.object(webapp, "SNPEDIA_DB", self.root / "no-index"), \
                patch.object(webapp, "LITVAR_DB", self.root / "no-litvar"), \
                patch.object(webapp, "_safe_step", return_value="skipped") as run:
            for available in (False, True):
                if available:
                    loci.touch()
                webapp._run_literature("demo", self.root, self.root / "log", lambda *_: None, 1)
                args = run.call_args.args[6:]
                self.assertEqual(args[args.index("--source") + 1], "dbsnp")
                self.assertEqual("--loci-db" in args, available)
                if available:
                    self.assertEqual(args[args.index("--loci-db") + 1], str(loci))


if __name__ == "__main__":
    unittest.main()
