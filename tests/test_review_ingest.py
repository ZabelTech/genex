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
import threading
import unittest
from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import asynccontextmanager, closing, contextmanager
from pathlib import Path
from threading import Event
from types import SimpleNamespace
from unittest.mock import Mock, patch

import build_callable_regions
import estimate_callable_regions
import webapp
from tests.test_variant_identity import BUNDLE
from mcp_server import artifacts, config, genome_summary, pgx, prs_refresh, publication, resources, tools
from mcp_server.errors import NotFound
from mcp_server.tool_guard import tool_guard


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
TEST_BUNDLE = webapp._ReferenceBundle(Path("synthetic.fa.gz"), Path("synthetic.vcf.gz"),
                                      {"chr1": 249250621})


@contextmanager
def synthetic_annotation(directory):
    """Run real SQLite import and publication with synthetic bash and bcftools output."""
    header = [line for line in VCF.splitlines() if line.startswith("#")]
    header.insert(-1, f"##GenoscopeDbSnpBundle={BUNDLE}")
    (directory / "input.rsid.vcf.gz").touch()
    commands = [
        SimpleNamespace(stdout=io.StringIO("=== Stage 1\n=== Stage 2\n"), wait=lambda: 0),
        SimpleNamespace(stdout=io.StringIO("chr1\t100\trs10\tA\tG\t100\tPASS\t.\t1/1\t30\n"),
                        wait=lambda: 0)]
    with patch.object(webapp, "_header_lines", return_value=header), \
            patch.object(webapp, "_reference_bundle", return_value=TEST_BUNDLE), \
            patch.object(webapp, "_require_declared_contigs"), \
            patch.object(webapp.subprocess, "Popen", side_effect=commands):
        yield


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
        self.assertEqual(webapp.parse_to_sqlite(filtered, self.db, {"build": "GRCh37"}), (2, 0))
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

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools required")
    def test_normalized_gvcf_placeholder_preserves_both_real_indel_calls(self):
        """One multi-allelic observation splits into two real ALTs and one 0/0 row."""
        from tests.test_clinical_variants import build_world, call, g, rec
        from tests.test_pharmacogenomics import bsite

        site = bsite("UGT1A1", "rs3064744")
        chrom, pos = site["chrom"], site["pos37"]
        catalog = [rec(chrom, pos, i, "C", alt, gene="UGT1A1:1")
                   for i, alt in enumerate(("CAT", "CATAT"), 1)]
        paths = build_world(self.root, [], catalog, [g("UGT1A1")])
        self.raw.write_text(
            "##fileformat=VCFv4.2\n"
            f"##contig=<ID=chr{chrom}>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
            f"chr{chrom}\t{pos}\t.\tC\tCAT,CATAT,<NON_REF>\t60\tPASS\t.\tGT:DP:GQ\t1/2:30:50\n")
        split = self.root / "split.vcf"
        subprocess.run(["bcftools", "norm", "-m", "-any", "-o", str(split), str(self.raw)],
                       check=True, capture_output=True)
        self.assertEqual(webapp.parse_to_sqlite(split, Path(paths["genome"]),
                                               {"build": "GRCh37"}), (3, 0))
        os.environ["GENOME_DB"] = paths["genome"]
        gene = pgx._pharmacogenomics("UGT1A1").genes[0]
        result = next(s for s in gene.sites if s.rsid == "rs3064744")
        self.assertEqual(result.genotype, "CATAT/CATATAT")
        findings = call(paths)
        self.assertEqual({f.alt for f in findings.findings}, {"CAT", "CATAT"})
        self.assertNotIn("Conflicting calls", " ".join(findings.notes))

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools required")
    def test_decimal_depth_and_quality_round_down(self):
        """Some callers write decimals. The import must not stop on them after hours of
        annotation, and 19.9 must stay below a threshold of 20."""
        self.raw.write_text(
            VCF.replace("ID=DP,Number=1,Type=Integer", "ID=DP,Number=1,Type=Float")
            .replace("##FILTER", '##FORMAT=<ID=GQ,Number=1,Type=Float,Description="Quality">\n##FILTER')
            .replace("GT:DP\t1/1:30", "GT:DP:GQ\t1/1:9.99:19.9").replace("GT:DP\t0/1:30", "GT:DP:GQ\t0/1:30:nan"))
        self.assertEqual(webapp.parse_to_sqlite(self.raw, self.db, {}), (3, 0))
        with closing(sqlite3.connect(self.db)) as db:
            self.assertEqual(db.execute("SELECT dp,gq FROM variants ORDER BY pos").fetchall(),
                             [(9, 19), (30, None), (30, None)])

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
        old = self._upload("previous")
        publish = self.enterContext(patch.object(webapp, "_publish_result"))
        for count in (0, 2):
            job = f"samples-{count}"
            webapp._job_dir(job).mkdir(parents=True)
            columns = self.header[-1].split("\t")[:8]
            if count:
                columns.extend(["FORMAT", "SAMPLE1", "SAMPLE2"])
            header = [*self.header[:-1], "\t".join(columns)]
            with self.subTest(count=count), patch.object(webapp, "_header_lines", return_value=header), \
                    patch.object(webapp.subprocess, "Popen") as start:
                webapp._run_job_body(job, self.raw)
                self.assertEqual(webapp._get(job)["state"], "error")
                self.assertIn("one VCF sample", webapp._get(job)["message"])
                with self.assertRaisesRegex(ValueError, "one VCF sample"):
                    webapp.parse_to_sqlite(self.raw, self.db, {})
                start.assert_not_called()
                publish.assert_not_called()
                self.assertEqual(config.genome_db_path(), str(old))

    def _reserve(self, job):
        with publication.writer(webapp.UPLOADS):
            publication.reserve(webapp.UPLOADS, job)

    def _upload(self, job, *, total=1, stamp="1", activate=True):
        self._reserve(job)
        directory = webapp._job_dir(job)
        directory.mkdir(parents=True)
        path = webapp._result_db(directory)
        with closing(sqlite3.connect(path)) as db, db:
            db.executescript(webapp.DDL)
            db.execute("INSERT INTO variants (chrom,pos,ref,alt) VALUES ('1',100,'G','T')")
            db.executemany("INSERT INTO meta VALUES (?,?)", [
                ("created_utc", "2025-01-01T10:00:00+00:00"), ("total_variants", str(total)),
                ("pipeline_exit_code", "0"), ("build", "GRCh37")])
            if stamp is not None:
                db.execute("INSERT INTO meta VALUES ('published_ns',?)", (stamp,))
        if activate and stamp and stamp.isdigit() and int(stamp) > 0:
            publication.activate(webapp.UPLOADS, job, adopt_legacy=True)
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
        state = json.loads(webapp.status(job).body)
        with self.subTest(path="status"):
            self.assertEqual(state["state"], "error")
        with self.subTest(path="downloads"):
            self.assertFalse(state["downloads"])
            self.assertFalse(webapp._is_done(job))

    def test_r02_failed_rebuild_preserves_previous_result(self):
        old = self._upload("existing")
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

    def test_only_a_positive_publication_stamp_can_make_a_result_available(self):
        # A successful parse, matching variant count and a valid creation date
        # are insufficient. Unmarked files must not reappear as new failed jobs.
        for job, stamp in (("unstamped", None), ("invalid", "invalid"),
                           ("zero", "0"), ("negative", "-1"), ("broken", "1")):
            path = self._upload(job, stamp=stamp, activate=False)
            if job == "broken":
                path.write_bytes(b"not sqlite")
            (path.parent / "input.vcf").touch()
            (path.parent / "run.log").touch()
            with self.subTest(job=job):
                self.assertIsNone(config.genome_db_path())
                self.assertIsNone(webapp.current()["job_id"])
                self.assertEqual(json.loads(webapp.status(job).body)["state"], "error")
                self.assertFalse(webapp._is_done(job))
                with self.assertRaises(webapp.HTTPException):
                    webapp.download(job, "sqlite")
                self.assertTrue(path.exists())
        published = self._upload("good")
        self.assertEqual(webapp.current()["job_id"], "good")
        self.assertEqual(config.genome_db_path(), str(published))

    def test_incompatible_latest_upload_must_not_fall_back_to_another_genome(self):
        older = self._upload("first")
        latest = self._upload("latest", stamp="2")
        with closing(sqlite3.connect(latest)) as db, db:
            db.execute("ALTER TABLE variants DROP COLUMN gq")
        # A schema change can make even a previously completed job unreadable.
        webapp._set("latest", state="done")
        for state in ("running server", "after restart"):
            with self.subTest(state=state):
                self.assertIsNone(config.genome_db_path())
                self.assertEqual(webapp.current(), {"job_id": "latest", "active_job_id": None,
                                                    "selection_state": "unavailable"})
                detail = json.loads(webapp.status("latest").body)
                self.assertEqual(detail["state"], "error")
                self.assertIn("reprocess", detail["message"].lower())
                self.assertFalse(detail["downloads"])
                self.assertFalse(webapp._is_done("latest"))
                with self.assertRaises(webapp.HTTPException):
                    webapp.download("latest", "sqlite")
                self.assertEqual(webapp.download("first", "sqlite").identity, publication.upload_identity(older))
            webapp._jobs.clear()

    def test_restart_keeps_an_interrupted_upload_visible_but_never_publishes_it(self):
        approved = self._upload("previous")
        partial = self._upload("interrupted", stamp="pending")
        (partial.parent / "input.vcf").touch()
        self.assertEqual(webapp.current()["job_id"], "interrupted")
        self.assertEqual(json.loads(webapp.status("interrupted").body)["state"], "error")
        self.assertFalse(webapp._is_done("interrupted"))
        self.assertEqual(config.genome_db_path(), str(approved))

    def test_publication_is_visible_before_a_wal_checkpoint(self):
        # A committed marker can still be in the journal. Using only the main
        # file's timestamps would silently keep serving another person's genome.
        first = self._upload("first")
        latest = self._upload("latest", stamp="pending")
        with closing(sqlite3.connect(latest)) as writer:
            writer.execute("PRAGMA journal_mode=WAL")
            writer.execute("INSERT INTO meta VALUES ('subject_name','sample')")
            writer.commit()
            self.assertEqual(config.genome_db_path(), str(first))
            webapp._publish_result(latest.parent)
            self.assertEqual(config.genome_db_path(), str(latest))
            self.assertTrue(webapp._is_done("latest"))

    def test_only_server_named_artifacts_belong_to_an_upload(self):
        directory = self._upload("current").parent
        for name in ("other.rsid.vcf.gz", "coverage.bed", "other.callable.bed"):
            (directory / name).touch()
        self.assertIsNone(webapp._coverage_track(directory))
        self.assertEqual(json.loads(webapp.status("current").body)["downloads"], ["sqlite"])
        with self.assertRaises(webapp.HTTPException):
            webapp.download("current", "vcf")
        for name in ("input.rsid.vcf.gz", "callable.bed.gz"):
            (directory / name).touch()
        self.assertEqual(webapp._coverage_track(directory), directory / "callable.bed.gz")
        self.assertEqual(webapp.download("current", "vcf").path, str(directory / "input.rsid.vcf.gz"))

    def test_summary_cannot_mix_genomes_during_publication(self):
        os.environ.pop("PUBMED_DB", None)
        for job, count in (("first", 3), ("second", 7)):
            path = self._upload(job, stamp="pending")
            with closing(sqlite3.connect(path)) as db, db:
                db.execute("INSERT INTO meta VALUES ('subject_name', ?)", (job,))
            with closing(sqlite3.connect(path.parent / "pubmed.sqlite")) as db, db:
                db.execute("CREATE TABLE articles(pmid, evidence_tier, retracted)")
                db.executemany("INSERT INTO articles(pmid) VALUES (?)", [(i,) for i in range(count)])

            artifacts.save(path.parent, {
                "metadata": artifacts.Stage.verified(path.parent, "metadata", artifacts.Counts(count, count, 0, 0))})
            if job == "first":
                publication.publish(path.parent)

        async def run():
            loop = asyncio.get_running_loop()
            metadata_read = loop.create_future()
            resume = Event()
            read_meta = genome_summary.meta_values

            def after_first_read(gn):
                meta = read_meta(gn)
                loop.call_soon_threadsafe(metadata_read.set_result, meta.get("subject_name"))
                if not resume.wait(15):
                    raise TimeoutError("release summary after metadata read")
                return meta

            with patch.object(genome_summary, "meta_values", after_first_read):
                summary = asyncio.create_task(tools.genome_summary())
                try:
                    subject = await asyncio.wait_for(asyncio.shield(metadata_read), timeout=10)
                    self.assertEqual(subject, "first")
                    pending = webapp._job_dir("second")
                    webapp._publish_result(pending)
                    self.assertEqual(config.genome_db_path(), str(webapp._result_db(pending)))
                finally:
                    resume.set()
                    first = await summary
            second = await tools.genome_summary()
            self.assertEqual((first.subject.name, first.annotation.literature_articles), ("first", 3))
            self.assertEqual((second.subject.name, second.annotation.literature_articles), ("second", 7))

        asyncio.run(run())

    def test_selection_is_lazy_and_resets_after_error(self):
        first = self._upload("first")

        @tool_guard
        async def synthetic():
            self.assertEqual(await asyncio.to_thread(config.genome_db_path), str(first))
            self._upload("second", stamp="2")
            self.assertEqual(await asyncio.to_thread(config.genome_db_path), str(first))
            raise NotFound("fixture", entity="test")

        async def run():
            with patch.object(config, "resolve_selection", wraps=config.resolve_selection) as select:
                await tools.query_variant(rsid="gs1")  # fails validation before reading the genome
                select.assert_not_called()
                self.assertEqual((await synthetic()).error_type, "not_found")
                select.assert_called_once()
            self.assertEqual(config.genome_db_path(), str(webapp._job_dir("second") / "result.sqlite"))

        asyncio.run(run())

    def test_regions_honor_the_same_aliases_as_variant_queries(self):
        genome = self._upload("regions", total=2)
        with closing(sqlite3.connect(genome)) as db, db:
            db.execute("INSERT INTO variants (chrom,pos,ref,alt) VALUES ('chrM',100,'G','T')")
        for requested, stored in (("chr1", "1"), ("MT", "chrM"), ("chrMT", "chrM")):
            with self.subTest(requested=requested):
                region = json.loads(asyncio.run(resources.region_resource(requested, "10", "200")))
                self.assertEqual([v["chrom"] for v in region["variants"]], [stored])

    def test_region_row_limit_reports_only_a_lower_bound(self):
        genome = self._upload("many", total=1002)
        with closing(sqlite3.connect(genome)) as db, db:
            db.executemany("INSERT INTO variants (chrom,pos,ref,alt) VALUES ('1',?,'G','T')",
                           [(i,) for i in range(101, 1102)])
        with patch.object(config, "max_response_chars", return_value=1_000_000):
            self.assertNotIn("truncated", resources._region("1", 100, 1099))
            region = resources._region("1", 100, 1101)
            self.assertTrue(region["truncated"])
            self.assertEqual(region["count"], 1000)
            self.assertIn("at least 1001", region["truncation"])
        with patch.object(config, "max_response_chars", return_value=4000):
            region = resources._region("1", 100, 1101)
            self.assertLessEqual(len(json.dumps(region)), 4000)
            self.assertIn("at least 1001", region["truncation"])

    def test_upload_rejects_unparseable_ages_before_creating_a_job(self):
        for age in ("²", "9" * 5000):
            with self.subTest(length=len(age)):
                with self.assertRaises(webapp.HTTPException) as bad:
                    asyncio.run(webapp.upload(SimpleNamespace(filename="a.vcf"), None,
                                              None, None, age))
                self.assertEqual(bad.exception.status_code, 400)
        self.assertFalse(webapp._jobs)
        self.assertFalse(webapp.UPLOADS.exists())

    def test_cleanup_refuses_upload_in_progress(self):
        async def save(file, directory, *_):
            with self.assertRaises(webapp.HTTPException) as error:
                webapp.clean()
            self.assertEqual(error.exception.status_code, 409)
            self.assertTrue(directory.is_dir())
            return directory / "input.vcf"

        with patch.object(webapp, "_save_upload", save), patch.object(webapp._executor, "submit"):
            result = asyncio.run(webapp.upload(SimpleNamespace(filename="a.vcf"), None,
                                               None, None, None))
        self.assertEqual(webapp._get(result["job_id"])["state"], "queued")

    def test_cancelled_upload_releases_job_and_files(self):
        publish = self.enterContext(patch.object(webapp, "_publish_result"))
        submit = self.enterContext(patch.object(webapp._executor, "submit"))
        async def cancel(file, directory, *_):
            (directory / "partial").touch()
            raise asyncio.CancelledError

        with patch.object(webapp, "_save_upload", cancel), self.assertRaises(asyncio.CancelledError):
            asyncio.run(webapp.upload(SimpleNamespace(filename="a.vcf"), None, None, None, None))
        self.assertFalse(webapp._jobs)
        self.assertFalse(any(f.is_dir() for f in webapp.UPLOADS.iterdir()))
        self.assertEqual(config.resolve_selection().state, "empty")
        submit.assert_not_called()
        publish.assert_not_called()

    def _submit_fixture(self):
        source = webapp.UploadFile(io.BytesIO(VCF.encode()), filename="synthetic.vcf")
        return asyncio.run(webapp.upload(source, None, None, None, None))["job_id"]

    def _worker_fixture(self):
        def annotate(worker, bundle):
            return worker.input_path, 0, None

        def build(worker, *_):
            with closing(sqlite3.connect(webapp._result_db(worker.directory))) as db, db:
                db.executescript(webapp.DDL)
                db.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
                db.execute("INSERT INTO meta VALUES ('published_ns', 'pending')")
            return 0, 0

        self.enterContext(patch.object(webapp._Upload, "validate", return_value=TEST_BUNDLE))
        self.enterContext(patch.object(webapp._Upload, "annotate", annotate))
        self.enterContext(patch.object(webapp._Upload, "build_database", build))
        self.enterContext(patch.object(webapp._Upload, "enrich", return_value=""))
        self.enterContext(patch.dict(os.environ, GENOSCOPE_KEEPAWAKE_URL="http://localhost/health",
                                     GENOSCOPE_KEEPAWAKE_INTERVAL="0.01"))
        self.enterContext(patch.object(prs_refresh.urllib.request, "urlopen"))
        pool = self.enterContext(ThreadPoolExecutor(max_workers=1, thread_name_prefix="fixture-upload"))
        self.enterContext(patch.object(webapp, "_executor", pool))
        return pool

    def _assert_worker_idle(self):
        with prs_refresh._awake_lock:
            pinger = prs_refresh._awake_thread
            self.assertEqual(prs_refresh._awake_n, 0)
        if pinger is not None:
            pinger.join(timeout=5)
            self.assertFalse(pinger.is_alive())
        self.assertIsNone(prs_refresh._awake_thread)

    def test_bad_keep_awake_intervals_fail_startup_and_reject_upload_before_reservation(self):
        @asynccontextmanager
        async def session():
            yield

        self.enterContext(patch.object(webapp.genoscope_mcp.session_manager, "run", session))

        async def start():
            async with webapp.lifespan(webapp.app):
                pass

        for value in ("invalid", "NaN", "inf", "0", "-1"):
            with patch.dict(os.environ,
                    GENOSCOPE_KEEPAWAKE_URL="http://localhost/health",
                    GENOSCOPE_KEEPAWAKE_INTERVAL=value):
                with self.subTest(value=value, boundary="startup"), \
                        patch.object(webapp, "UPLOADS", self.root / "startup"):
                    with self.assertRaisesRegex(ValueError, "GENOSCOPE_KEEPAWAKE_INTERVAL"):
                        asyncio.run(start())
                    self.assertFalse(webapp.UPLOADS.exists())
                with self.subTest(value=value, boundary="upload"), \
                        patch.object(webapp._executor, "submit") as submit:
                    with self.assertRaises(webapp.HTTPException) as unavailable:
                        self._submit_fixture()
                    self.assertEqual(unavailable.exception.status_code, 503)
                    self.assertFalse(webapp._jobs)
                    self.assertFalse(webapp.UPLOADS.exists())
                    submit.assert_not_called()
        self._assert_worker_idle()

    def test_rejected_submission_cannot_replay_after_executor_thread_start_failure(self):
        pool = self._worker_fixture()
        old = self._upload("previous")
        prior = config.resolve_selection()
        start = threading.Thread.start

        def fail_executor_start(thread):
            if thread.name.startswith("fixture-upload"):
                raise RuntimeError("could not start executor thread")
            start(thread)

        with patch.object(pool, "submit", side_effect=RuntimeError("rejected")):
            with self.assertRaises((webapp.HTTPException, RuntimeError)) as rejected:
                self._submit_fixture()
        with patch.object(threading.Thread, "start", fail_executor_start):
            with self.assertRaises((webapp.HTTPException, RuntimeError)) as failed_start:
                self._submit_fixture()
        self.assertEqual(config.resolve_selection(), prior)
        self.assertEqual([p for p in webapp.UPLOADS.iterdir() if p.is_dir()], [old.parent])
        self.assertFalse(webapp._jobs)
        self._assert_worker_idle()
        self.assertEqual(webapp.clean()["removed"], 1)

        validate = webapp._Upload.validate
        job = self._submit_fixture()
        pool.submit(lambda: None).result(timeout=5)
        validate.assert_called_once()
        self.assertEqual(list(webapp._jobs), [job])
        self.assertEqual(webapp._job_status(job)["state"], "done")
        self.assertEqual(config.resolve_selection().job_id, job)
        self._assert_worker_idle()
        for error in (rejected.exception, failed_start.exception):
            self.assertIsInstance(error, webapp.HTTPException)
            self.assertEqual(error.status_code, 503)

    def test_health_stays_open_for_the_app_itself_exactly_while_work_runs(self):
        # Fly stops the machine when no request is open at its check, so a job needs one
        # open request throughout. Strangers must not be able to keep the machine running.
        def ask(token):
            headers = [(prs_refresh.HOLD_HEADER.lower().encode(), token.encode())]
            return webapp.health(webapp.Request({"type": "http", "headers": headers}))

        async def scenario():
            with prs_refresh.keep_awake():
                self.assertIsInstance(ask("guess"), dict)
                body = ask(prs_refresh.hold_token).body_iterator
                for _ in range(3):
                    self.assertTrue(await anext(body))
            with self.assertRaises(StopAsyncIteration):
                await anext(body)

        with patch.dict(os.environ, GENOSCOPE_KEEPAWAKE_URL="http://localhost/health"), \
                patch("urllib.request.urlopen"):
            asyncio.run(scenario())

    def test_received_upload_keeps_the_machine_awake_before_its_job_starts(self):
        # Once the bytes are here the browser may leave, but saving and checking them
        # takes a while. Nothing else would keep the machine running meanwhile.
        seen = []

        async def save(*_):
            seen.append(prs_refresh.awake())
            raise webapp.HTTPException(400, "stop here")

        async def received(*_):
            return SimpleNamespace(values={}, files={
                "file": webapp.UploadFile(io.BytesIO(b"x"), filename="a.vcf")})

        with patch.dict(os.environ, GENOSCOPE_KEEPAWAKE_URL="http://localhost/health"), \
                patch("urllib.request.urlopen"), patch.object(webapp, "_save_upload", save), \
                patch.object(webapp, "read_form", received), \
                self.assertRaises(webapp.HTTPException) as stopped:
            asyncio.run(webapp.receive_upload(None))
        self.assertEqual((stopped.exception.status_code, seen), (400, [True]))
        self.assertFalse(prs_refresh.awake())

    def test_keep_awake_thread_failure_finishes_accepted_job_and_allows_retry(self):
        pool = self._worker_fixture()
        self._upload("previous")
        prior = config.resolve_selection()
        start = threading.Thread.start

        def fail_ping_start(thread):
            if thread.name == "keep-awake":
                raise RuntimeError("could not start ping thread")
            start(thread)

        with patch.object(threading.Thread, "start", fail_ping_start):
            job = self._submit_fixture()
            pool.submit(lambda: None).result(timeout=5)
        webapp._Upload.validate.assert_not_called()
        failed = webapp._job_status(job)
        self.assertEqual(failed["state"], "error")
        self.assertIn("ended_at", failed)
        self.assertEqual(config.resolve_selection(), prior)
        self._assert_worker_idle()
        self.assertEqual(webapp.clean()["removed"], 2)

        retry = self._submit_fixture()
        pool.submit(lambda: None).result(timeout=5)
        self.assertEqual(webapp._job_status(retry)["state"], "done")
        self.assertEqual(config.resolve_selection().job_id, retry)
        self._assert_worker_idle()

    def test_future_completion_observes_cancellation_and_unhandled_worker_exit(self):
        pool = self._worker_fixture()
        self._upload("previous")
        prior = config.resolve_selection()
        for event in ("cancelled", "returned"):
            with self.subTest(event=event):
                future = Future()
                if event == "cancelled":
                    future.cancel()
                else:
                    future.set_result(None)
                with patch.object(pool, "submit", return_value=future):
                    job = self._submit_fixture()
                self.assertEqual(webapp._job_status(job)["state"], "error")
                self.assertEqual(config.resolve_selection(), prior)
        with patch.object(webapp._Upload, "validate", side_effect=SystemExit("synthetic worker exit")), \
                self.assertLogs(webapp.__name__, "ERROR") as messages:
            job = self._submit_fixture()
            pool.submit(lambda: None).result(timeout=5)
        self.assertIn("SystemExit", messages.output[0])
        self.assertEqual(webapp._job_status(job)["state"], "error")
        self.assertEqual(config.resolve_selection(), prior)
        self._assert_worker_idle()
        self.assertEqual(webapp.clean()["removed"], 4)

        def inline(fn, *args):
            future = Future()
            future.set_result(fn(*args))
            return future

        with patch.object(pool, "submit", inline):
            retry = self._submit_fixture()
        self.assertEqual(webapp._job_status(retry)["state"], "done")
        self._assert_worker_idle()

    def test_keep_awake_teardown_failure_keeps_committed_result(self):
        pool = self._worker_fixture()
        self._upload("previous")
        teardown = Event()
        release = Event()

        @contextmanager
        def fail_after_release():
            with prs_refresh.keep_awake():
                yield
                teardown.set()
                if not release.wait(5):
                    raise TimeoutError("test did not release teardown")
            raise RuntimeError("synthetic teardown failure")

        with patch.object(webapp, "keep_awake", fail_after_release):
            job = self._submit_fixture()
            try:
                self.assertTrue(teardown.wait(5))
                self.assertEqual(config.resolve_selection().job_id, job)
                self.assertEqual(webapp._job_status(job)["state"], "running")
                with self.assertRaises(webapp.HTTPException) as busy:
                    webapp.clean()
                self.assertEqual(busy.exception.status_code, 409)
            finally:
                release.set()
                pool.submit(lambda: None).result(timeout=5)
        self.assertEqual(webapp._job_status(job)["state"], "done")
        self.assertEqual(config.resolve_selection().job_id, job)
        self.assertEqual(webapp.download(job, "sqlite").identity,
                         publication.upload_identity(webapp._result_db(webapp._job_dir(job))))
        self._assert_worker_idle()
        retry = self._submit_fixture()
        pool.submit(lambda: None).result(timeout=5)
        self.assertEqual(webapp._job_status(retry)["state"], "done")
        self.assertEqual(config.resolve_selection().job_id, retry)
        self._assert_worker_idle()
        self.assertEqual(webapp.clean()["removed"], 3)

    def test_worker_releases_busy_state_even_when_the_log_is_unwritable(self):
        webapp._job_dir("failed").mkdir(parents=True)
        with patch.object(webapp, "_header_lines", return_value=self.header), \
                patch("builtins.open", side_effect=OSError("disk full")):
            webapp._run_job_body("failed", self.raw)
        self.assertEqual(webapp._get("failed")["state"], "error")
        self.assertEqual(webapp.clean()["removed"], 1)

    def test_cleanup_never_claims_an_unremoved_genome_was_deleted(self):
        old = self._upload("old")
        webapp._set("old", state="done")
        self.assertEqual(webapp.current()["active_job_id"], "old")
        # A concurrent writer may remove a temporary file before rmtree unlinks it.
        for failure in (PermissionError(), FileNotFoundError("missing journal")):
            with self.subTest(error=failure), \
                    patch.object(webapp.shutil, "rmtree", side_effect=failure):
                with self.assertRaises(webapp.HTTPException) as unavailable:
                    webapp.clean()
                self.assertEqual(unavailable.exception.status_code, 503)
                self.assertTrue(old.exists())
                self.assertIsNotNone(webapp._get("old"))
                self.assertEqual(webapp.current(), {"job_id": None, "active_job_id": None,
                                                    "selection_state": "cleared"})
                self.assertIsNone(config.genome_db_path())

        self.assertEqual(webapp.clean(), {"ok": True, "removed": 1})
        self.assertFalse(old.exists())

    def test_cleanup_distinguishes_unreadable_uploads_from_missing_uploads(self):
        self.assertEqual(webapp.clean(), {"ok": True, "removed": 0})
        old = self._upload("old")
        webapp._set("old", state="done")
        with patch("os.scandir", side_effect=PermissionError), \
                self.assertRaises(webapp.HTTPException) as unavailable:
            webapp.clean()
        self.assertEqual(unavailable.exception.status_code, 503)
        self.assertTrue(old.exists())
        self.assertIsNotNone(webapp._get("old"))

    def test_cleanup_tolerates_an_already_deleted_job(self):
        self._upload("old")
        webapp._set("old", state="done")
        remove = shutil.rmtree

        def removed_elsewhere(path):
            remove(path)
            raise FileNotFoundError

        with patch.object(webapp.shutil, "rmtree", side_effect=removed_elsewhere):
            self.assertEqual(webapp.clean(), {"ok": True, "removed": 0})
        self.assertIsNone(webapp._get("old"))

    def test_cleanup_does_not_forget_jobs_created_while_removing_old_files(self):
        old = self._upload("old")
        webapp._set("old", state="done")
        remove = shutil.rmtree

        def remove_and_queue(path, **kw):
            webapp._set("another", state="queued")
            remove(path, **kw)

        with patch.object(webapp.shutil, "rmtree", side_effect=remove_and_queue):
            self.assertEqual(webapp.clean()["removed"], 1)
        self.assertFalse(old.exists())
        self.assertEqual(webapp._get("another"), {"state": "queued"})

    @unittest.skipUnless(hasattr(os, "killpg"), "requires POSIX process groups")
    def test_timeout_stops_descendants_holding_the_output_pipe(self):
        old = self._upload("previous")
        webapp._job_dir("slow").mkdir(parents=True)
        script = self.root / "slow.sh"
        script.write_text("(sleep 1 && touch survived) &\nwait\n")
        processes = []
        spawn = subprocess.Popen

        def capture(*args, **kwargs):
            processes.append(spawn(*args, **kwargs))
            return processes[-1]

        with patch.object(webapp, "_header_lines", return_value=self.header), \
                patch.object(webapp, "_reference_bundle", return_value=TEST_BUNDLE), \
                patch.object(webapp, "_require_declared_contigs"), \
                patch.object(webapp.subprocess, "Popen", side_effect=capture), \
                patch.object(webapp, "_publish_result") as publish, \
                patch.object(webapp, "ANNOTATE", script), patch.object(webapp, "PIPELINE_TIMEOUT", 0.1):
            webapp._run_job_body("slow", self.raw)
        publish.assert_not_called()
        self.assertEqual(config.genome_db_path(), str(old))
        proc, = processes
        self.assertTrue(proc.stdout.closed)
        self.assertLess(proc.returncode, 0)
        self.assertEqual(webapp._get("slow")["state"], "error")
        self.assertIn("timeout", webapp._get("slow")["message"])
        self.assertFalse((webapp._job_dir("slow") / "survived").exists())

    def test_r02_exclusive_lock_never_switches_to_a_different_genome(self):
        self._upload("older")
        latest = self._upload("latest", stamp="2")
        self.assertEqual(config.genome_db_path(), str(latest))
        with closing(sqlite3.connect(latest)) as writer:
            writer.execute("BEGIN EXCLUSIVE")
            self.assertIsNone(config.genome_db_path())
            with self.assertRaises(webapp.HTTPException) as error:
                webapp.status("latest")
            self.assertEqual(error.exception.status_code, 503)
            self.assertIsNone(webapp._get("latest"))
        self.assertEqual(config.genome_db_path(), str(latest))
        self.assertEqual(json.loads(webapp.status("latest").body)["state"], "done")

    def _run_worker(self, job, *, bed, outcome):
        directory = webapp._job_dir(job)
        directory.mkdir(parents=True)
        if bed:
            (directory / "callable.bed").touch()
        observed = []

        def step(job_id, phase, log_path, job_dir, script, *args):
            if phase == "callable":
                observed.append((config.genome_db_path(), args))
                return {"done": 0, "skipped": 2, "failed": 1}[outcome]
            return 2

        with synthetic_annotation(directory), \
                patch.object(webapp, "_run_step", side_effect=step), \
                patch.object(webapp, "_publish_result", wraps=webapp._publish_result) as publish:
            webapp._run_job_body(job, self.raw)
        if outcome == "failed" or (bed and outcome == "skipped"):
            publish.assert_not_called()
        else:
            publish.assert_called_once_with(directory)
        self.assertEqual(webapp._get(job)["phase_outcomes"]["callable"][0], outcome)
        self.assertEqual(len(observed), 1)
        if bed:
            args = observed[0][1]
            self.assertEqual(args[args.index("--vcf") + 1], self.raw.name)
        return observed[0][0]

    def test_r02_only_publish_after_required_steps_and_recover_in_order(self):
        old = self._upload("old")
        self.assertEqual(self._run_worker("new", bed=False, outcome="skipped"), str(old))
        path = webapp._result_db(webapp._job_dir("new"))
        self.assertEqual(config.genome_db_path(), str(path))
        self.assertEqual(self._run_worker("latest", bed=True, outcome="done"), str(path))
        latest = webapp._result_db(webapp._job_dir("latest"))
        path.touch()
        (path.parent / "prs_refresh.log").touch()
        webapp._jobs.clear()
        self.assertEqual(config.genome_db_path(), str(latest))
        self.assertEqual(webapp.current()["job_id"], "latest")
        self.assertEqual(json.loads(webapp.status("latest").body)["state"], "done")
        self.assertEqual(webapp.download("latest", "sqlite").identity, publication.upload_identity(latest))
        self._reserve("uploading")
        uploading = webapp._job_dir("uploading")
        uploading.mkdir()
        (uploading / "input.vcf.gz").touch()
        os.utime(uploading / "input.vcf.gz", (2_000_000_000, 2_000_000_000))
        self.assertEqual(webapp.current()["job_id"], "uploading")
        self.assertEqual(config.genome_db_path(), str(latest))

    def test_current_reattaches_newer_upload_even_when_earlier_one_finishes(self):
        old = self._upload("first")
        source = old.parent / "input.vcf"
        source.touch()
        os.utime(source, (1000, 1000))
        self._reserve("second")
        second = webapp._job_dir("second")
        second.mkdir()
        (second / "input.vcf.gz").touch()
        os.utime(second / "input.vcf.gz", (2000, 2000))
        for state in ("queued", "running", "error"):
            webapp._set("second", state=state)
            with self.subTest(state=state):
                self.assertEqual(webapp.current()["job_id"], "second")
                self.assertEqual(config.genome_db_path(), str(old))
        os.utime(second / "input.vcf.gz", (900, 900))
        # Touches and clock skew cannot overwrite the last submission.
        self.assertEqual(webapp.current(), {"job_id": "second", "active_job_id": "first",
                                            "selection_state": "active"})

    def test_r02_coverage_failure_keeps_previous_genome_even_after_restart(self):
        old = self._upload("old")
        for bed, outcome in ((False, "failed"), (True, "skipped"), (True, "failed")):
            job = f"{bed}-{outcome}"
            self.assertEqual(self._run_worker(job, bed=bed, outcome=outcome), str(old))
            self.assertEqual(webapp._get(job)["state"], "error")
            webapp._jobs.clear()
            self.assertEqual(json.loads(webapp.status(job).body)["state"], "error")
            self.assertFalse(webapp._is_done(job))
            self.assertEqual(config.genome_db_path(), str(old))

    def test_no_depth_or_filtered_calls_skips_without_inventing_coverage(self):
        directory = webapp._job_dir("no-depth")
        directory.mkdir(parents=True)
        source = directory / "input.vcf"
        source.write_text(VCF.replace(":30", ":.").replace("\tLowQual\t", "\tPASS\t"))

        def run(command, **kwargs):
            command = command[6:]
            if Path(command[1]).name == "estimate_callable_regions.py":
                rc = estimate_callable_regions.main(
                    [str(directory / command[2]), command[3], str(directory / command[4])])
                return SimpleNamespace(returncode=rc)
            return SimpleNamespace(returncode=2)

        with synthetic_annotation(directory), patch.object(subprocess, "run", side_effect=run), \
                patch.object(estimate_callable_regions, "main", wraps=estimate_callable_regions.main) as estimate:
            webapp._run_job_body("no-depth", source)
        estimate.assert_called_once_with([str(source), "--genome", str(directory / "result.sqlite")])
        job = webapp._get("no-depth")
        self.assertEqual(job["state"], "done")
        self.assertEqual(job["phase_outcomes"]["callable"][0], "skipped")
        self.assertFalse((directory / "callable.estimated.bed").exists())
        self.assertFalse(asyncio.run(tools.genome_summary()).coverage.available)

    def test_publication_error_leaves_pending_result_unavailable_after_restart(self):
        old = self._upload("previous")
        self._reserve("interrupted")
        directory = webapp._job_dir("interrupted")
        directory.mkdir()
        source = directory / "input.vcf"
        source.write_text(VCF)
        with synthetic_annotation(directory), patch.object(webapp, "_run_step", return_value=2), \
                patch.object(webapp, "_publish_result", side_effect=sqlite3.OperationalError("disk full")) as publish:
            webapp._run_job_body("interrupted", source)
        publish.assert_called_once_with(directory)
        self.assertEqual(webapp._get("interrupted")["message"], "disk full")
        self.assertEqual(webapp._publication(directory), "pending")
        for restart in (False, True):
            if restart:
                webapp._jobs.clear()
            status = json.loads(webapp.status("interrupted").body)
            self.assertEqual((status["state"], status["downloads"]), ("error", []))
            self.assertEqual(webapp.current(), {"job_id": "interrupted", "active_job_id": "previous",
                                                "selection_state": "active"})
            self.assertEqual(config.genome_db_path(), str(old))
            with self.assertRaises(webapp.HTTPException) as unavailable:
                webapp.download("interrupted", "sqlite")
            self.assertEqual(unavailable.exception.status_code, 404)

    def test_optional_failures_record_all_outcomes_and_still_publish(self):
        scripts = {
            "catalogs": "prepare_catalogs.py",
            "prs_precompute": "build_prs_precomputed.py",
            "allele_freq": "build_allele_freq.py",
            "genome_summary": "build_genome_summary.py",
            "pmids": "rsid_to_pmid.py",
        }
        index = self.root / "index.db"
        index.touch()
        self.enterContext(patch.object(webapp, "LITVAR_DB", index))
        for failed, script in scripts.items():
            directory = webapp._job_dir(failed)
            directory.mkdir(parents=True)
            live = []

            def run(command, **kwargs):
                from tests.test_optional_outputs import successful_step
                command = command[6:]
                if Path(command[1]).name == script:
                    live.append(json.loads(webapp.status(failed).body))
                    if failed == "prs_precompute":
                        raise subprocess.TimeoutExpired(command, kwargs["timeout"])
                    return SimpleNamespace(returncode=1)
                else:
                    successful_step(Path(command[1]).name, command[2:])
                return SimpleNamespace(returncode=0)

            with self.subTest(failed=failed), synthetic_annotation(directory), \
                    patch.object(subprocess, "run", side_effect=run):
                webapp._run_job_body(failed, self.raw)
                during, = live
                self.assertEqual((during["state"], during["phase"], during["downloads"]),
                                 ("running", failed, []))
                expected = dict.fromkeys(["normalize", "annotate", "build_db", "callable", *scripts], "done")
                expected[failed] = "failed"
                outcomes = webapp._get(failed)["phase_outcomes"]
                self.assertEqual({key: value for key, (value, _) in outcomes.items()}, expected)
                status = json.loads(webapp.status(failed).body)
                self.assertEqual((status["state"], status["phase"]), ("done", "done"))
                self.assertIn("sqlite", status["downloads"])
                self.assertEqual(config.genome_db_path(), str(directory / "result.sqlite"))
                visible = list(expected.items())
                self.assertEqual([(r["key"], r["status"]) for r in status["phases"]], visible)
                self.assertEqual([r["key"] for r in during["phases"]], [k for k, _ in visible])
                summary = asyncio.run(tools.genome_summary())
                self.assertEqual(summary.variants.total, 1)
                self.assertIsNone(summary.frequency)

    def test_required_failures_keep_guidance_without_disclosing_paths(self):
        for key, error, expected in (("bad_contig", ValueError("VCF contig /private/CANARY"), "GRCh37"),
                                     ("timeout", TimeoutError("/private/CANARY"), "timed out"),
                                     ("exception", RuntimeError("/private/CANARY"), "Verify")):
            directory = webapp._job_dir(key)
            directory.mkdir(parents=True)
            with synthetic_annotation(directory), patch.object(webapp, "_require_declared_contigs", side_effect=error):
                webapp._run_job_body(key, self.raw)
            status = json.loads(webapp.status(key).body)
            self.assertEqual(status["state"], "error")
            self.assertIn(expected, status["message"])
            self.assertNotIn("CANARY", json.dumps(status))
            self.assertEqual(status["downloads"], [])
            self.assertFalse((directory / "result.sqlite").exists())

    def test_optional_builder_outcomes_survive_restart_independently(self):
        import build_allele_freq
        import build_genome_summary

        sites = self.root / "sites.gz"
        panel = ("##fileformat=VCFv4.2\n##genoscope_freq_source=synthetic\n"
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr1\t100\t.\tA\tG\t.\tPASS\tAC=2;AN=10;AF=0.2\n")
        sites.write_bytes(subprocess.check_output(["bgzip", "-c"], input=panel.encode()))
        for target in ("allele_freq", "genome_summary"):
            for fault, expected in (("exit", "failed"), ("exception", "failed"),
                                    ("timeout", "timeout"), ("skip", "skipped"), ("ok", "done")):
                with self.subTest(target=target, fault=fault):
                    job = f"{target}-{fault}"
                    directory = webapp._job_dir(job)
                    directory.mkdir(parents=True)
                    genome = directory / "result.sqlite"
                    (directory / "run.log").write_text("private-path-CANARY")
                    active = []

                    def run(command, **kwargs):
                        phase = command[4]
                        if phase == target:
                            active.append(json.loads(webapp.status(job).body))
                            if fault == "timeout":
                                raise subprocess.TimeoutExpired(["private-path-CANARY"], 1)
                            if fault == "exception":
                                raise RuntimeError("private-path-CANARY")
                            if fault in ("exit", "skip"):
                                return SimpleNamespace(returncode=1 if fault == "exit" else 2)
                        if phase == "allele_freq":
                            rc = build_allele_freq.main(["--genome", str(genome), "--sites", str(sites)])
                        elif phase == "genome_summary":
                            rc = build_genome_summary.main(["--genome", str(genome)])
                        else:
                            rc = 2
                        return SimpleNamespace(returncode=rc)

                    with synthetic_annotation(directory), patch.object(subprocess, "run", side_effect=run):
                        webapp._run_job_body(job, self.raw)
                    self.assertEqual(len(active), 1)
                    self.assertEqual(active[0]["downloads"], [])
                    self.assertNotIn("CANARY", json.dumps(active))
                    self.assertEqual(dict((r["key"], r["status"]) for r in active[0]["phases"])[target],
                                     "active")
                    for restart in (False, True):
                        if restart:
                            webapp._jobs.clear()
                        view = json.loads(webapp.status(job).body)
                        self.assertEqual(view["state"], "done")
                        self.assertEqual(view["downloads"], ["sqlite", "vcf"])
                        self.assertNotIn("CANARY", json.dumps(view))
                        self.assertEqual(view["log_tail"], "")
                        rows = {r["key"]: r for r in view["phases"]}
                        self.assertEqual(len(rows), 9)
                        for phase in ("allele_freq", "genome_summary"):
                            self.assertEqual(rows[phase]["status"], expected if phase == target else "done")
                        if restart:
                            self.assertTrue(all(r["elapsed"] is None for r in rows.values()))
                            self.assertIsNone(view["elapsed_total"])
                        self.assertEqual(config.genome_db_path(), str(genome))
                        summary = asyncio.run(tools.genome_summary())
                        self.assertEqual(summary.variants.total, 1)
                        self.assertEqual(summary.frequency is None, target == "allele_freq" and fault != "ok")
                    with closing(sqlite3.connect(genome)) as db:
                        stored = db.execute("SELECT value FROM meta WHERE key='genome_summary_stats'").fetchone()
                        self.assertEqual(stored is None, target == "genome_summary" and fault != "ok")

    def test_r14_zero_annotated_ids_still_harvests_by_position(self):
        genome = self._upload("unannotated")  # chr 1, pos 100, G>T, NULL rsid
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
            self.assertIn("--local-db", params)
            return real_step(job, phase, *params)

        with patch.object(webapp, "_safe_step", side_effect=offline):
            webapp._run_literature(*args)
        self.assertIn("rs123\t900\t", (genome.parent / "pmids.tsv").read_text())

    def test_r14_loci_catalog_is_optional(self):
        loci = self.root / "snpedia.db"
        os.environ["SNPEDIA_DB"] = str(loci)
        directory = self._upload("demo", stamp="pending").parent
        index = self.root / "index.db"
        index.touch()
        with patch.object(webapp, "SNPEDIA_DB", index), \
                patch.object(webapp, "LITVAR_DB", self.root / "no-litvar"), \
                patch.object(webapp, "_safe_step", return_value="skipped") as run:
            for available in (False, True):
                if available:
                    loci.touch()
                webapp._run_literature("demo", directory, self.root / "log", lambda *_: None, 1)
                args = run.call_args.args[6:]
                self.assertEqual(args[args.index("--snpedia-db") + 1], str(index))
                self.assertEqual("--loci-db" in args, available)
                if available:
                    self.assertEqual(args[args.index("--loci-db") + 1], str(loci))


if __name__ == "__main__":
    unittest.main()
