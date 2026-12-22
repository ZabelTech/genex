"""Offline publication faults across the web and MCP boundaries."""
from __future__ import annotations

import asyncio
import json
import os
import shutil
import sqlite3
import subprocess
import tempfile
import unittest
from contextlib import chdir, closing
from pathlib import Path
from unittest.mock import patch

import pmc_fulltext
import pmid_metadata
import rsid_to_pmid
import webapp
from mcp_server import admission, artifacts, config, publication, tools
from tests.test_variant_identity import CATALOG_META
from tests.test_publication_sessions import corpus, stage


def successful_step(script, args):
    """Provide outputs to worker-order tests that stub the child processes."""
    if script not in webapp.LIT_SCRIPTS.values():
        return
    report = args[args.index("--report") + 1]
    work = Path(report).parent
    counts = artifacts.Counts(1, 1, 0, 0)
    if script == "rsid_to_pmid.py":
        (work / "pmids.tsv").write_text("rsid\tpmid\tsource\nrs10\t1\tsnpedia\n")
    elif script == "pmid_metadata.py":
        with closing(sqlite3.connect(work / "pubmed.sqlite")) as db, db:
            db.executescript(pmid_metadata.DDL)
            db.execute("INSERT INTO articles(pmid,raw_xml) VALUES ('1','<Article/>')")
    else:
        (work / "fulltext").mkdir()
        with closing(sqlite3.connect(work / "fulltext/manifest.sqlite")) as db, db:
            db.executescript(pmc_fulltext.DDL)
            db.execute("INSERT INTO fulltext(pmid,status) VALUES ('1','no_pmcid')")
        counts = artifacts.Counts(1, 0, 1, 0)
    counts.write(report)


class OptionalOutputs(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.dict(os.environ, GENOME_DB="", PUBMED_DB="", FULLTEXT_MANIFEST=""))
        self.enterContext(patch.object(webapp, "UPLOADS", self.root / "uploads"))
        self.enterContext(patch.object(webapp, "_jobs", {}))

    def status(self, job):
        return json.loads(webapp.status(job.name).body)

    def verify_downloads(self, job, allowed):
        webapp._jobs.clear()
        status = self.status(job)
        self.assertEqual(status["state"], "done")
        self.assertEqual(set(status["downloads"]), set(allowed))
        for key in ("sqlite", "pmids", "pubmed", "fulltext"):
            if key in allowed:
                self.assertEqual(webapp.download(job.name, key).status_code, 200)
            else:
                with self.assertRaises(webapp.HTTPException) as missing:
                    webapp.download(job.name, key)
                self.assertEqual(missing.exception.status_code, 404)
        return status.get("literature")

    def test_orphans_in_new_and_legacy_jobs_never_prove_completion(self):
        for legacy in (False, True):
            job = stage(self.root, f"job{legacy}", "0/1")
            with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
                db.execute("DELETE FROM meta WHERE key='literature_v1'")
                if legacy:
                    db.execute("UPDATE meta SET value='1' WHERE key='published_ns'")
            (job / "pmids.tsv").write_text("partial")
            (job / "fulltext.tgz").write_bytes(b"truncated")
            if legacy:
                publication.activate(job.parent, job.name, adopt_legacy=True)
            else:
                publication.publish(job)
            with self.subTest(legacy=legacy, reader="web"):
                self.verify_downloads(job, ["sqlite"])
            for explicit in (False, True):
                with self.subTest(legacy=legacy, explicit=explicit), patch.dict(os.environ):
                    if explicit:
                        os.environ.update(PUBMED_DB=str(job / "pubmed.sqlite"),
                                          FULLTEXT_MANIFEST=str(job / "fulltext/manifest.sqlite"))
                    self.assertIsNone(asyncio.run(tools.genome_summary()).annotation.literature_articles)
                    self.assertTrue(asyncio.run(tools.search_literature(pmid="125")).error)
                with self.subTest(legacy=legacy, manifest=True, explicit=explicit), patch.dict(os.environ):
                    shared = self.root / f"mirror{legacy}{explicit}.db"
                    corpus(shared, "Shared")
                    os.environ["PUBMED_DB"] = str(shared)
                    if explicit:
                        os.environ["FULLTEXT_MANIFEST"] = str(job / "fulltext/manifest.sqlite")
                    self.assertEqual(asyncio.run(tools.search_literature(query="pagingdoc")).total_matches, 0)

    def process(self, fault="none"):
        """Real child entry points against fake upstream services."""
        name = f"job-{fault}"
        job = webapp.UPLOADS / name
        with publication.writer(job.parent):
            publication.reserve(job.parent, name)
        job.mkdir()
        webapp.Enrichment(True, True, True).save(job)
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            db.executescript(webapp.DDL + CATALOG_META)
            db.execute("INSERT INTO meta VALUES ('build','GRCh37')")
            db.execute("INSERT INTO meta VALUES ('published_ns','pending')")
            db.executemany("INSERT INTO variants (chrom,pos,ref,alt,rsid,rsid_status) "
                           "VALUES ('1',?,'A','T',?,'matched')",
                           [(1, "rs1"), (2, "rs2")])
        self.codes = {}
        self.work = None

        def step(job_id, phase, log_path, directory, script, *args):
            self.work = Path(args[args.index("--report") + 1]).parent
            webapp._enter_phase(job_id, phase)
            with chdir(directory):
                if phase == "pmids":
                    rc = rsid_to_pmid.main(list(args))
                elif phase == "metadata":
                    if fault == "interrupted":
                        # Simulate the child dying after committing its first batch.
                        path = self.work / "pubmed.sqlite"
                        with closing(sqlite3.connect(path)) as db, db:
                            db.executescript(pmid_metadata.DDL)
                            db.execute("INSERT INTO articles(pmid) VALUES ('125')")
                        raise subprocess.TimeoutExpired(script, 1)
                    rc = pmid_metadata.main(list(args))
                    if fault == "limit":
                        raise admission.Full("child work")
                else:
                    rc = pmc_fulltext.main(list(args))
            self.codes[phase] = rc
            return rc

        def lookup(url, **kwargs):
            if "elink.fcgi" not in url:
                if fault == "interrupted":
                    raise TimeoutError("converter failed")
                return {"records": [{"pmid": n, "pmcid": f"PMC{n}"} for n in ("125", "126")]}
            if fault == "pmids" and "id=2" in url:
                raise TimeoutError("unanswered rsID")
            return {"linksets": [{"ids": [n], "linksetdbs": [] if fault == "no-hit" else
                                   [{"linkname": "snp_pubmed", "links": [124 + n]}]}
                                  for n in (1, 2) if f"id={n}" in url]}

        def request(url, data, **kwargs):
            n = data["id"]
            if fault == "metadata" and n == "126":
                raise TimeoutError("efetch failed")
            return (f"<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>{n}</PMID>"
                    "<Article><ArticleTitle>synthetic</ArticleTitle></Article></MedlineCitation>"
                    f"<PubmedData><ArticleIdList><ArticleId IdType='pmc'>PMC{n}</ArticleId></ArticleIdList>"
                    "</PubmedData></PubmedArticle></PubmedArticleSet>").encode()

        def fetch(pmcid):
            if pmcid == "PMC126":
                status = "error" if fault == "fulltext" else "not_open_access"
                return status, None, None, None, None
            return "downloaded", b"<article/>", None, None, None

        def broken_archive(src, dest):
            dest.write_bytes(b"truncated")
            raise OSError("no space left")

        if fault == "archive":
            self.enterContext(patch.object(webapp, "_make_tgz", broken_archive))
        with patch.object(webapp, "_run_step", side_effect=step), \
                patch.object(webapp, "LITVAR_DB", self.root / "absent"), \
                patch.object(webapp, "SNPEDIA_DB", self.root / "absent"), \
                patch.dict(os.environ, SNPEDIA_DB=str(self.root / "absent")), \
                patch.object(rsid_to_pmid.ncbi, "get_json", side_effect=lookup), \
                patch.object(pmid_metadata.ncbi, "request", side_effect=request), \
                patch.object(pmid_metadata, "EFETCH_BATCH", 1), \
                patch.object(pmc_fulltext, "s3_fetch_fulltext", side_effect=fetch):
            webapp._run_literature(name, job, job / "log", lambda *_: None, 2)
        publication.publish(job)
        webapp._set(name, state="done")
        self.assertEqual(config.genome_db_path(), str(job / "result.sqlite"))
        return job

    def test_partial_zero_exit_at_each_stage(self):
        for fault, allowed in [("pmids", []), ("metadata", ["pmids", "fulltext"]),
                               ("fulltext", ["pmids", "pubmed"])]:
            with self.subTest(fault=fault):
                job = self.process(fault)
                self.assertEqual(self.codes[fault], 0)
                self.assertEqual(webapp._get(job.name)["phase_outcomes"][fault][0], "failed")
                live = self.status(job)["literature"]
                restart = self.verify_downloads(job, ["sqlite", *allowed])
                self.assertEqual(live, restart)
                self.assertEqual(restart[fault], dict(status="failed", counts=dict(
                    requested=2, completed=1, unavailable=0, failed=1)))
                if fault == "pmids":
                    self.assertEqual(self.codes, {"pmids": 0})
                if fault == "metadata":
                    os.environ["PUBMED_DB"] = str(self.work / "pubmed.sqlite")
                    self.assertTrue(asyncio.run(tools.search_literature(pmid="125")).error)
                    del os.environ["PUBMED_DB"]
                if fault == "fulltext":
                    os.environ["FULLTEXT_MANIFEST"] = str(self.work / "fulltext/manifest.sqlite")
                    self.assertEqual(asyncio.run(tools.search_literature(query="synthetic")).total_matches, 0)
                    del os.environ["FULLTEXT_MANIFEST"]

    def test_valid_no_hits_need_no_downstream_requests(self):
        job = self.process("no-hit")
        stages = self.verify_downloads(job, ["sqlite", "pmids"])
        self.assertEqual(stages["pmids"], dict(status="done", counts=dict(
            requested=2, completed=0, unavailable=2, failed=0)))
        self.assertEqual(self.codes, {"pmids": 0})
        self.assertEqual([stages[p]["status"] for p in ("metadata", "fulltext")], ["skipped"] * 2)

    def test_interrupted_metadata_and_failed_id_conversion_are_private(self):
        job = self.process("interrupted")
        stages = self.verify_downloads(job, ["sqlite", "pmids"])
        self.assertTrue((self.work / "pubmed.sqlite").exists())
        self.assertFalse((job / "pubmed.sqlite").exists())
        self.assertEqual(stages["metadata"]["status"], "failed")
        self.assertEqual(stages["fulltext"]["counts"]["failed"], 2)
        self.assertIsNone(asyncio.run(tools.genome_summary()).annotation.literature_articles)

    def test_limit_reached_by_literature_keeps_the_genome(self):
        """A whole genome cites more articles than one upload may hold. That must cost the
        literature, not the finished result, and leave none of the partial files behind."""
        job = self.process("limit")
        stages = self.verify_downloads(job, ["sqlite", "pmids", "fulltext"])
        self.assertEqual(stages["metadata"], dict(status="failed", counts=dict(
            requested=2, completed=0, unavailable=0, failed=2)))
        self.assertFalse((self.work / "pubmed.sqlite").exists())

    def test_partial_archive_withholds_manifest_too(self):
        job = self.process("archive")
        stages = self.verify_downloads(job, ["sqlite", "pmids", "pubmed"])
        self.assertEqual(stages["fulltext"]["status"], "failed")
        self.assertEqual(self.codes["fulltext"], 0)
        self.assertEqual(asyncio.run(tools.search_literature(pmid="125")).articles[0].title, "synthetic")
        self.assertEqual(asyncio.run(tools.search_literature(query="synthetic")).total_matches, 0)

    def test_completed_outputs_require_unchanged_files_and_proof(self):
        job = self.process()
        stages = self.verify_downloads(job, ["sqlite", "pmids", "pubmed", "fulltext"])
        self.assertEqual(stages["fulltext"]["counts"], dict(
            requested=2, completed=1, unavailable=1, failed=0))
        self.assertEqual(asyncio.run(tools.search_literature(query="synthetic")).total_matches, 1)
        (job / "fulltext.tgz").write_bytes(b"truncated")
        self.verify_downloads(job, ["sqlite", "pmids", "pubmed"])
        self.assertEqual(asyncio.run(tools.search_literature(query="synthetic")).total_matches, 0)
        replacement = job / "replacement"
        replacement.write_bytes((job / "pubmed.sqlite").read_bytes())
        replacement.replace(job / "pubmed.sqlite")
        self.verify_downloads(job, ["sqlite", "pmids"])
        self.assertTrue(asyncio.run(tools.search_literature(pmid="125")).error)
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            db.execute("UPDATE meta SET value='invalid' WHERE key='literature_v1'")
        self.verify_downloads(job, ["sqlite"])

    def test_reactivated_copy_cannot_reuse_literature_proof_from_original(self):
        job = self.process()
        original = ["sqlite", "pmids", "pubmed", "fulltext"]
        self.verify_downloads(job, original)
        copy = self.root / "restored"
        uploads = shutil.copytree(webapp.UPLOADS, copy / "uploads")
        with patch.object(config, "SCRIPT_DIR", copy), patch.object(webapp, "UPLOADS", uploads):
            publication.activate(uploads, job.name)
            self.verify_downloads(uploads / job.name, ["sqlite"])
            self.assertTrue(asyncio.run(tools.search_literature(pmid="125")).error)
            self.assertIsNone(asyncio.run(tools.genome_summary()).annotation.literature_articles)
        self.verify_downloads(job, original)

    def test_worker_exit_after_a_verified_stage_does_not_activate_the_job(self):
        from concurrent.futures import Future
        from tests.test_review_ingest import VCF, synthetic_annotation

        old = stage(self.root, "old", "0/1")
        publication.publish(old)
        job = old.parent / "cancelled"
        with publication.writer(job.parent):
            publication.reserve(job.parent, job.name)
        job.mkdir()
        webapp.Enrichment(True, True, False).save(job)
        source = job / "input.vcf"
        source.write_text(VCF)

        def step(job_id, phase, log_path, directory, script, *args):
            if phase == "metadata":
                raise asyncio.CancelledError
            successful_step(script, args)
            return 0

        future = Future()
        with synthetic_annotation(job), patch.object(webapp, "_run_step", step), \
                self.assertRaises(asyncio.CancelledError):
            webapp._run_job_body(job.name, source)
        future.cancel()
        with self.assertLogs(webapp._logger, level="ERROR"):
            webapp._upload_finished(job.name, future)
        self.assertTrue((job / "pmids.tsv").exists())
        self.assertEqual(self.status(job)["state"], "error")
        webapp._jobs.clear()
        self.assertEqual(self.status(job)["downloads"], [])
        self.assertEqual(config.genome_db_path(), str(old / "result.sqlite"))
        with self.assertRaises(webapp.HTTPException):
            webapp.download(job.name, "pmids")
        self.assertEqual(asyncio.run(tools.search_literature(pmid="125")).articles[0].title,
                         "old pagingdoc one")
