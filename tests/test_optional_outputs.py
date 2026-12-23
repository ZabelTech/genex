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
from dataclasses import asdict
from pathlib import Path
from unittest.mock import patch

import rsid_to_pmid
import webapp
from mcp_server import admission, artifacts, config, publication, tools
from tests.test_variant_identity import CATALOG_META
from tests.test_publication_sessions import corpus, stage


def successful_step(script, args):
    """Provide the PMID list to worker-order tests that stub the child processes."""
    if script == "rsid_to_pmid.py":
        Path(args[args.index("-o") + 1]).write_text("rsid\tpmid\tsource\nrs10\t1\tsnpedia\n")
        artifacts.Counts(1, 1, 0, 0).write(args[args.index("--report") + 1])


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
        """The real child entry point against a local index."""
        name = f"job-{fault}"
        job = webapp.UPLOADS / name
        with publication.writer(job.parent):
            publication.reserve(job.parent, name)
        job.mkdir()
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            db.executescript(webapp.DDL + CATALOG_META)
            db.execute("INSERT INTO meta VALUES ('build','GRCh37')")
            db.execute("INSERT INTO meta VALUES ('published_ns','pending')")
            db.executemany("INSERT INTO variants (chrom,pos,ref,alt,rsid,rsid_status) "
                           "VALUES ('1',?,'A','T',?,'matched')",
                           [(1, "rs1"), (2, "rs2")])
        index = self.root / "index.db"
        index.unlink(missing_ok=True)
        with closing(sqlite3.connect(index)) as db, db:
            db.execute("CREATE TABLE rsid2pmid(rsid TEXT,pmid TEXT)")
            if fault != "no-hit":
                db.execute("INSERT INTO rsid2pmid VALUES ('rs1','125')")
        self.work = None

        def step(job_id, phase, log_path, directory, script, *args):
            output = Path(args[args.index("-o") + 1])
            self.work = output.parent
            webapp._enter_phase(job_id, phase)
            with chdir(directory):
                code = rsid_to_pmid.main(list(args))
            if fault == "timeout":
                raise subprocess.TimeoutExpired(script, 1)
            if fault == "limit":
                raise admission.Full("child work")
            if fault == "truncated":
                output.write_text("".join(output.read_text().splitlines(keepends=True)[:-1]))
            return code

        with patch.object(webapp, "_run_step", side_effect=step), \
                patch.object(webapp, "LITVAR_DB", index), \
                patch.object(webapp, "SNPEDIA_DB", self.root / "absent"), \
                patch.dict(os.environ, SNPEDIA_DB=str(self.root / "absent")):
            webapp._run_literature(name, job, job / "log", lambda *_: None, 2)
        publication.publish(job)
        webapp._set(name, state="done")
        self.assertEqual(config.genome_db_path(), str(job / "result.sqlite"))
        return job

    def test_incomplete_pmid_list_is_withheld(self):
        """The list is offered as complete. A shorter one would hide papers without a trace."""
        counts = dict(requested=2, completed=1, unavailable=1, failed=0)
        for fault in ("timeout", "truncated"):
            with self.subTest(fault=fault):
                job = self.process(fault)
                self.assertEqual(webapp._get(job.name)["phase_outcomes"]["pmids"][0], "failed")
                live = self.status(job)["literature"]
                self.assertEqual(live, {"pmids": dict(status="failed", counts=counts)})
                self.assertEqual(self.verify_downloads(job, ["sqlite"]), live)
                self.assertTrue((self.work / "pmids.tsv").exists())

    def test_valid_no_hits_are_a_complete_list(self):
        job = self.process("no-hit")
        self.assertEqual(self.verify_downloads(job, ["sqlite", "pmids"]), {"pmids": dict(
            status="done", counts=dict(requested=2, completed=0, unavailable=2, failed=0))})

    def test_limit_reached_by_literature_keeps_the_genome(self):
        """A full volume share must cost the PMID list, not the finished result after
        hours of work, and leave none of the partial files behind."""
        job = self.process("limit")
        stages = self.verify_downloads(job, ["sqlite"])
        self.assertEqual(stages["pmids"]["status"], "failed")
        self.assertFalse(self.work.exists())

    def with_articles(self):
        """A result from the time when each upload could fetch its own articles."""
        job = stage(self.root, "former", "0/1")
        (job / "pmids.tsv").write_text("rsid\tpmid\tsource\nrs2\t125\tdbsnp\n")
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            pmids = artifacts.Stage.verified(job, "pmids", artifacts.Counts(1, 1, 0, 0))
            db.execute("UPDATE meta SET value=json_set(value,'$.pmids',json(?)) WHERE key='literature_v1'",
                       (json.dumps(asdict(pmids)),))
        publication.publish(job)
        return job

    def test_completed_outputs_require_unchanged_files_and_proof(self):
        job = self.with_articles()
        stages = self.verify_downloads(job, ["sqlite", "pmids", "pubmed", "fulltext"])
        self.assertEqual(stages["fulltext"]["counts"], dict(
            requested=8, completed=6, unavailable=2, failed=0))
        self.assertGreater(asyncio.run(tools.search_literature(query="pagingdoc")).total_matches, 0)
        (job / "fulltext.tgz").write_bytes(b"truncated")
        self.verify_downloads(job, ["sqlite", "pmids", "pubmed"])
        self.assertEqual(asyncio.run(tools.search_literature(query="pagingdoc")).total_matches, 0)
        replacement = job / "replacement"
        replacement.write_bytes((job / "pubmed.sqlite").read_bytes())
        replacement.replace(job / "pubmed.sqlite")
        self.verify_downloads(job, ["sqlite", "pmids"])
        self.assertTrue(asyncio.run(tools.search_literature(pmid="125")).error)
        with closing(sqlite3.connect(job / "result.sqlite")) as db, db:
            db.execute("UPDATE meta SET value='invalid' WHERE key='literature_v1'")
        self.verify_downloads(job, ["sqlite"])

    def test_reactivated_copy_cannot_reuse_literature_proof_from_original(self):
        job = self.with_articles()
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
        source = job / "input.vcf"
        source.write_text(VCF)
        index = self.root / "index.db"
        index.touch()

        def step(job_id, phase, log_path, directory, script, *args):
            successful_step(script, args)
            return 0

        future = Future()
        with synthetic_annotation(job), patch.object(webapp, "_run_step", step), \
                patch.object(webapp, "LITVAR_DB", index), \
                patch.object(webapp, "save_outcomes", side_effect=asyncio.CancelledError), \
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
