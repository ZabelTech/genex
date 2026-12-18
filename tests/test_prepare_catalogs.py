"""Hermetic tests for prepare_catalogs.py — the catalog prerequisites a deployment can
build for itself (DEPLOY.md §0 steps 5b and 6).

Why this script exists: two deployments shipped without `genoset_attrs` because deriving
it was a manual step, and the failure was silent — `query_findings(genoset=...)` answered
"genoset table not built" while a plain `query_findings()` returned no genoset findings at
all. The tests below pin the two properties that make the automatic version safe to run
unattended: it never replaces a working catalog with a broken one, and it does nothing
when there is nothing to do.
"""
from __future__ import annotations

import json
import os
import sqlite3
import sys
import tempfile
import unittest
from contextlib import closing
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import prepare_catalogs                                          # noqa: E402

GENOSET_PAGE = ("{{Genoset|magnitude=2.5|repute=Bad|summary=Lactose intolerance risk}}"
                "\nsome prose")
CRITERIA_PAGE = "{{and|{{gt|rs4988235(C;C)}}|{{gt|rs182549(C;C)}}}}"


def _page(pid, title, wikitext):
    return (pid, title, "2025-01-01", json.dumps({"revisions": [{"*": wikitext}]}))


def make_snpedia(path, *, pages=True):
    """A minimal snpedia.db: `snpedia_pages` plus an unrelated table, so the tests can
    assert nothing else is lost in the swap."""
    with closing(sqlite3.connect(path)) as c:
        c.executescript("""
            CREATE TABLE snpedia_pages (page_id INTEGER, title TEXT, fetched_at TEXT,
                raw_json TEXT);
            CREATE TABLE genotype_attrs (rsid TEXT, genotype TEXT, magnitude REAL);
        """)
        if pages:
            c.executemany("INSERT INTO snpedia_pages VALUES (?,?,?,?)", [
                _page(1, "Gs100", GENOSET_PAGE),
                _page(2, "Gs100/criteria", CRITERIA_PAGE),
                _page(3, "Rs4988235", "a genotype page, not a genoset"),
            ])
        c.execute("INSERT INTO genotype_attrs VALUES ('rs4988235','(C;C)',2.5)")
        c.commit()


def tables(path):
    with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as c:
        return {r[0] for r in c.execute(
            "SELECT name FROM sqlite_master WHERE type='table'")}


class EnsureGenosetsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(__import__("shutil").rmtree, self.tmp, True)
        self.db = os.path.join(self.tmp, "snpedia.db")

    def test_derives_the_table_when_it_is_missing(self):
        """The gap this script closes: a seeded catalog with every table but this one."""
        make_snpedia(self.db)
        self.assertNotIn("genoset_attrs", tables(self.db))
        self.assertTrue(prepare_catalogs.ensure_genosets(self.db, log=lambda *_: None))
        self.assertIn("genoset_attrs", tables(self.db))
        with closing(sqlite3.connect(f"file:{self.db}?mode=ro", uri=True)) as c:
            c.row_factory = sqlite3.Row
            r = c.execute("SELECT * FROM genoset_attrs").fetchall()
        self.assertEqual([x["genoset"] for x in r], ["gs100"])
        self.assertEqual(r[0]["magnitude"], 2.5)
        self.assertEqual(r[0]["repute"], "Bad")
        self.assertIsNotNone(r[0]["criteria"])

    def test_nothing_else_in_the_catalog_is_lost(self):
        """It is swapped in wholesale, so the other tables have to survive the copy."""
        make_snpedia(self.db)
        before = tables(self.db)
        prepare_catalogs.ensure_genosets(self.db, log=lambda *_: None)
        self.assertEqual(before - tables(self.db), set())
        with closing(sqlite3.connect(f"file:{self.db}?mode=ro", uri=True)) as c:
            self.assertEqual(
                c.execute("SELECT count(*) FROM genotype_attrs").fetchone()[0], 1)

    def test_a_second_run_does_nothing(self):
        """Idempotent: it runs on every genome job, so a no-op has to be free and quiet."""
        make_snpedia(self.db)
        self.assertTrue(prepare_catalogs.ensure_genosets(self.db, log=lambda *_: None))
        mtime = os.path.getmtime(self.db)
        self.assertFalse(prepare_catalogs.ensure_genosets(self.db, log=lambda *_: None))
        self.assertEqual(os.path.getmtime(self.db), mtime)   # not rewritten

    def test_a_failed_derivation_leaves_the_live_catalog_untouched(self):
        """The whole point of deriving onto a copy: `derive_genosets` runs with
        journal_mode=OFF, so writing the live file in place would expose the server's
        read-only readers to a half-written table. A raising derive must leave both the
        original and the directory exactly as they were."""
        make_snpedia(self.db)
        with open(self.db, "rb") as fh:
            before = fh.read()
        listing = sorted(os.listdir(self.tmp))
        import build_snpedia_db
        with mock.patch.object(build_snpedia_db, "derive_genosets",
                               side_effect=RuntimeError("boom")):
            with self.assertRaises(RuntimeError):
                prepare_catalogs.ensure_genosets(self.db, log=lambda *_: None)
        with open(self.db, "rb") as fh:
            self.assertEqual(fh.read(), before)
        self.assertEqual(sorted(os.listdir(self.tmp)), listing)   # no .tmp left behind

    def test_an_empty_derivation_is_refused_rather_than_swapped_in(self):
        """A catalog that parses to zero genosets is a broken parse, not a valid answer:
        swapping it in would turn a loud "not built" into a silent "no genosets exist"."""
        make_snpedia(self.db)
        with open(self.db, "rb") as fh:
            before = fh.read()
        import build_snpedia_db
        real = build_snpedia_db.derive_genosets

        def empty(path):
            real(path)                                   # creates the table
            with closing(sqlite3.connect(path)) as c:
                c.execute("DELETE FROM genoset_attrs")    # ...then yields nothing
                c.commit()
            return 0

        with mock.patch.object(build_snpedia_db, "derive_genosets", side_effect=empty):
            with self.assertRaises(RuntimeError):
                prepare_catalogs.ensure_genosets(self.db, log=lambda *_: None)
        with open(self.db, "rb") as fh:
            self.assertEqual(fh.read(), before)

    def test_a_catalog_with_no_pages_to_derive_from_is_an_error_not_a_silent_skip(self):
        make_snpedia(self.db, pages=True)
        with closing(sqlite3.connect(self.db)) as c:
            c.execute("DROP TABLE snpedia_pages")
            c.commit()
        with self.assertRaises(RuntimeError):
            prepare_catalogs.ensure_genosets(self.db, log=lambda *_: None)

    def test_a_missing_catalog_file_is_nothing_to_do(self):
        """Not every deployment has snpedia.db; that is a skip, not a failure."""
        self.assertFalse(prepare_catalogs.ensure_genosets(
            os.path.join(self.tmp, "absent.db"), log=lambda *_: None))


class EnsureSitesTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(__import__("shutil").rmtree, self.tmp, True)

    def test_a_prepared_sites_file_is_left_alone(self):
        """setup.sh must not be invoked when the file and its index are already there —
        this runs on every genome job and the download is 1.4 GB."""
        sites = os.path.join(self.tmp, "sites.vcf.gz")
        for p in (sites, sites + ".tbi"):
            with open(p, "wb") as fh:
                fh.write(b"x")
        with mock.patch.dict(os.environ, {"ALLELE_FREQ_SITES": sites}), \
                mock.patch.object(prepare_catalogs.subprocess, "run") as run:
            self.assertFalse(prepare_catalogs.ensure_sites_file(log=lambda *_: None))
        run.assert_not_called()

    def test_a_sites_file_without_its_index_is_rebuilt(self):
        """An interrupted prepare leaves the data file with no .tbi; treating that as
        done would feed build_allele_freq a file it cannot seek."""
        sites = os.path.join(self.tmp, "sites.vcf.gz")
        with open(sites, "wb") as fh:
            fh.write(b"x")
        with mock.patch.dict(os.environ, {"ALLELE_FREQ_SITES": sites}), \
                mock.patch.object(prepare_catalogs.subprocess, "run",
                                  return_value=mock.Mock(returncode=0)) as run:
            self.assertTrue(prepare_catalogs.ensure_sites_file(log=lambda *_: None))
        run.assert_called_once()
        self.assertEqual(run.call_args.kwargs["env"]["FREQ_ONLY"], "1")
        self.assertEqual(run.call_args.kwargs["env"]["FREQ_OUT"], sites)

    def test_a_failing_setup_is_raised_not_swallowed(self):
        sites = os.path.join(self.tmp, "sites.vcf.gz")
        with mock.patch.dict(os.environ, {"ALLELE_FREQ_SITES": sites}), \
                mock.patch.object(prepare_catalogs.subprocess, "run",
                                  return_value=mock.Mock(returncode=3)):
            with self.assertRaises(RuntimeError):
                prepare_catalogs.ensure_sites_file(log=lambda *_: None)


class ExitCodeTests(unittest.TestCase):
    """webapp.py `_safe_step` reads these: 0 done, 2 skipped, anything else failed."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(__import__("shutil").rmtree, self.tmp, True)
        self.db = os.path.join(self.tmp, "snpedia.db")
        make_snpedia(self.db)

    def test_zero_when_something_was_built(self):
        self.assertEqual(prepare_catalogs.main(
            ["--snpedia", self.db, "--skip-sites"]), 0)

    def test_two_when_there_was_nothing_to_do(self):
        prepare_catalogs.main(["--snpedia", self.db, "--skip-sites"])
        self.assertEqual(prepare_catalogs.main(
            ["--snpedia", self.db, "--skip-sites"]), 2)

    def test_one_when_a_prerequisite_could_not_be_built(self):
        with closing(sqlite3.connect(self.db)) as c:
            c.execute("DROP TABLE snpedia_pages")
            c.commit()
        self.assertEqual(prepare_catalogs.main(
            ["--snpedia", self.db, "--skip-sites"]), 1)

    def test_one_failure_does_not_stop_the_other_prerequisite(self):
        """Both are attempted: a broken snpedia.db must not cost the sites file."""
        with closing(sqlite3.connect(self.db)) as c:
            c.execute("DROP TABLE snpedia_pages")
            c.commit()
        sites = os.path.join(self.tmp, "sites.vcf.gz")
        with mock.patch.dict(os.environ, {"ALLELE_FREQ_SITES": sites}), \
                mock.patch.object(prepare_catalogs.subprocess, "run",
                                  return_value=mock.Mock(returncode=0)) as run:
            self.assertEqual(prepare_catalogs.main(["--snpedia", self.db]), 1)
        run.assert_called_once()


class PipelineWiringTests(unittest.TestCase):
    def test_the_phase_runs_before_the_steps_that_depend_on_it(self):
        from pathlib import Path

        import webapp
        from tests.test_review_ingest import VCF, synthetic_annotation

        directory = Path(self.enterContext(tempfile.TemporaryDirectory())) / "job"
        directory.mkdir()
        webapp.Enrichment(True, True, True).save(directory)
        source = directory / "input.vcf"
        source.write_text(VCF)
        calls = []
        publish = webapp._publish_result

        def step(job, phase, log_path, job_dir, script, *args):
            from tests.test_optional_outputs import successful_step
            if phase == "catalogs":
                self.assertEqual(args, ("--skip-sites",))
            calls.append((phase, script))
            successful_step(script, args)
            return 0

        def record_publication(path):
            calls.append(("publish", path))
            publish(path)

        with mock.patch.object(webapp, "UPLOADS", directory.parent), \
                mock.patch.object(webapp, "_jobs", {}), synthetic_annotation(directory), \
                mock.patch.object(webapp, "_run_step", side_effect=step), \
                mock.patch.object(webapp, "_publish_result", side_effect=record_publication):
            webapp._run_job_body("job", source)
            self.assertEqual(webapp._get("job")["state"], "done")
        self.assertEqual(calls, [
            ("callable", "estimate_callable_regions.py"),
            ("catalogs", "prepare_catalogs.py"),
            ("prs_precompute", "build_prs_precomputed.py"),
            ("allele_freq", "build_allele_freq.py"),
            ("genome_summary", "build_genome_summary.py"),
            ("pmids", "rsid_to_pmid.py"),
            ("metadata", "pmid_metadata.py"),
            ("fulltext", "pmc_fulltext.py"),
            ("publish", directory),
        ])
