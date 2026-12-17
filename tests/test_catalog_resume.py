"""Partial downloads and interrupted builds cannot turn into complete model rows."""

import gzip
import io
import sqlite3
import tempfile
import threading
import unittest
from contextlib import closing, redirect_stderr
from pathlib import Path
from unittest.mock import patch

import build_prs_models as models
import prs_catalog_build as stream

HEADER = ("#pgs_id=PGS1\n#genome_build=GRCh37\n#variants_number=2\n#weight_type=beta\n"
          "hm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect\n")
FIRST = "1\t10\tA\tG\t1.0\t0.2\n"
SECOND = "2\t20\tT\tC\t0.5\t0.1\n"


class CatalogResumeTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.scores = self.root / "scores"
        self.scores.mkdir()
        self.db = self.root / "prs.db"
        self.file = self.scores / "PGS1.txt"
        self.done = self.root / "done"
        self.done.mkdir()

    def ingest(self):
        return models.ingest(str(self.scores), {}, str(self.db), incremental=True)

    def test_partial_text_download_is_retried_even_if_one_row_parses(self):
        manifest = self.root / "manifest"
        manifest.write_text("PGS1\n")
        args = ["--incremental", "--scores-dir", str(self.scores), "-o", str(self.db),
                "--manifest", str(manifest)]
        for partial in (FIRST, FIRST + "2\t20\tT\tC", FIRST + "2\t20\tT\tC\t0",
                        FIRST + SECOND[:-2]):
            self.file.write_text(HEADER + partial)
            with self.subTest(data=partial), redirect_stderr(io.StringIO()):
                self.assertEqual(models.main(args), 3)
                with closing(sqlite3.connect(self.db)) as db:
                    self.assertEqual(models.complete_scores(db), set())
        self.file.write_text(HEADER + FIRST + SECOND)
        self.assertEqual(models.main(args), 0)
        with closing(sqlite3.connect(self.db)) as db:
            self.assertEqual(db.execute("SELECT COUNT(*) FROM prs_models").fetchone()[0], 2)

    def test_static_input_and_complete_gzip_allow_an_unterminated_final_line(self):
        data = (HEADER + FIRST + SECOND).rstrip()
        self.file.write_text(data)
        self.assertEqual(len(models.parse_scorefile(str(self.file))[1]), 2)
        self.file.unlink()
        self.file.with_suffix(".txt.gz").write_bytes(gzip.compress(data.encode()))
        self.assertEqual(self.ingest()["scores"], 1)

    def test_real_harmonisation_loss_stays_visible(self):
        self.file.write_text(HEADER + FIRST + SECOND.replace("2\t20", "\t"))
        self.assertEqual(self.ingest()["scores"], 1)
        with closing(sqlite3.connect(self.db)) as db:
            self.assertEqual(db.execute("SELECT variants_number,COUNT(pos) FROM prs_scores "
                                       "JOIN prs_models USING(score_id)").fetchone(), (2, 1))

    def test_unusable_frequencies_do_not_enter_imputation(self):
        self.file.write_text(HEADER + FIRST.replace("0.2", "inf") + SECOND.replace("0.1", "-0.3"))
        _, variants = models.parse_scorefile(str(self.file))
        self.assertEqual([v["freq"] for v in variants], [None, None])

    def test_missing_database_does_not_inherit_done_markers(self):
        marker = self.done / "PGS1"
        note = self.done / "notes"
        note.write_text("not a score")
        with patch.multiple(stream, DONE=str(self.done), DB=str(self.db)):
            for empty_schema in (False, True):
                if empty_schema:
                    with closing(sqlite3.connect(self.db)) as db:
                        models.create_schema(db)
                marker.touch()
                with self.subTest(schema=empty_schema):
                    self.assertEqual(stream._completed_markers(), set())
                    self.assertFalse(marker.exists())
                    self.assertTrue(note.exists())

    def test_uncommitted_gzip_cannot_be_retired_as_done(self):
        src = self.scores / "PGS1_hmPOS_GRCh37.txt.gz"
        src.write_bytes(gzip.compress((HEADER + FIRST).encode()))
        with patch.multiple(stream, SCORES=str(self.scores), DONE=str(self.done),
                            DB=str(self.db), CATS=None, LOG=str(self.root / "log"),
                            MIN_FREE_GB=0, ROOT=str(self.root), VAR_BUDGET=0,
                            stat=stream.stat.copy()), patch.object(stream.done_downloading,
                            "is_set", return_value=True), patch.object(stream.pending, "release"):
            stream.ingester()
            self.assertFalse((self.done / "PGS1").exists())
            with closing(sqlite3.connect(self.db)) as db:
                self.assertFalse(models.complete_scores(db))
            self.assertTrue(src.exists())
            src.write_bytes(gzip.compress((HEADER + FIRST + SECOND).encode()))
            stream.ingester()
            self.assertTrue((self.done / "PGS1").exists())
            self.assertFalse(src.exists())

    def test_ingest_failure_reaches_cli_and_unblocks_downloads(self):
        stop = threading.Event()
        with patch.multiple(stream, ROOT=str(self.root), DB=str(self.db), SCORES=str(self.scores),
                            DONE=str(self.done), LOG=str(self.root / "log"), stop=stop,
                            done_downloading=threading.Event(), load_manifest=lambda: [],
                            reporter=lambda total: None, CATS=str(self.root / "missing.json")):
            with self.assertRaises(FileNotFoundError):
                stream.main()
            self.assertTrue(stop.is_set())

    def test_cli_signals_incomplete_on_corrupt_cached_download(self):
        path = self.scores / "PGS1_hmPOS_GRCh37.txt.gz"
        path.write_bytes(b"partial")
        with patch.multiple(stream, ROOT=str(self.root), DB=str(self.db), SCORES=str(self.scores),
                            DONE=str(self.done), LOG=str(self.root / "log"),
                            stop=threading.Event(), done_downloading=threading.Event(),
                            stat=stream.stat.copy(), load_manifest=lambda: [("PGS1", 2)],
                            reporter=lambda total: None, CATS=None, MIN_FREE_GB=0), \
                patch.object(stream.pending, "release"):
            self.assertEqual(stream.main(), 3)
            self.assertTrue(path.exists())
            self.assertFalse((self.done / "PGS1").exists())
