"""Direct checks for keyword parsing and the PubMed corpus contract."""

import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from mcp_server.errors import GenoscopeError, NotFound
from mcp_server.retrieval import (
    BM25_ABSTRACT_W, BM25_TITLE_W, TIER_LABEL, fts_phrases, fts_query, like_or,
    norm_pmid, pubmed, qdisplay, reformulate_suggestion, row_retracted, terms, tier_label,
)


class KeywordTests(unittest.TestCase):
    def test_normalization_and_display(self):
        self.assertEqual(terms(None), [])
        self.assertEqual(terms(" alpha beta "), ["alpha beta"])
        self.assertEqual(terms([" alpha beta ", " ", " gamma\n"]), ["alpha beta", "gamma"])
        self.assertEqual(terms(("alpha", 123)), ["alpha", "123"])
        self.assertEqual(qdisplay([" alpha beta ", "", "gamma"]), "alpha beta OR gamma")
        self.assertEqual(qdisplay("  "), "")

    def test_query_preserves_quoted_phrases_and_handles_empty_groups(self):
        self.assertEqual(fts_phrases('alpha "beta gamma" "" "unfinished phrase'),
                         ['"alpha"', '"beta gamma"', '"unfinished phrase"'])
        self.assertEqual(fts_query(['alpha "beta gamma"', '" "', '-786 T/C']),
                         '("alpha" "beta gamma") OR ("-786" "T/C")')
        self.assertIsNone(fts_query([' ', '""', '" "']))

    def test_fts_combines_terms_and_preserves_phrase_adjacency(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("CREATE VIRTUAL TABLE articles_fts USING fts5(title)")
            db.executemany("INSERT INTO articles_fts(title) VALUES (?)", [
                ("alpha beta gamma",), ("beta alpha gamma",), ("alpha",), ("Site -786 T/C",),
            ])
            for value, expected in (
                (["alpha beta", "-786 T/C"], [1, 2, 4]),
                (['"alpha beta" gamma', "alpha NOT gamma"], [1]),
            ):
                with self.subTest(value=value):
                    rows = db.execute("SELECT rowid FROM articles_fts "
                                      "WHERE articles_fts MATCH ? ORDER BY rowid",
                                      (fts_query(value),))
                    self.assertEqual([row[0] for row in rows], expected)

    def test_like_fallback_keeps_each_item_as_a_substring(self):
        clause, params = like_or(["alpha beta", "reader's note"], "title", "abstract")
        self.assertEqual(params, ["%alpha beta%", "%alpha beta%", "%reader's note%",
                                  "%reader's note%"])
        with closing(sqlite3.connect(":memory:")) as db:
            db.execute("CREATE TABLE articles(title, abstract)")
            db.executemany("INSERT INTO articles VALUES (?, ?)", [
                ("about alpha beta today", None), ("other", "a reader's note"),
                ("alpha", "beta"), ("beta alpha", None),
            ])
            rows = db.execute(f"SELECT rowid FROM articles WHERE {clause} ORDER BY rowid", params)
            self.assertEqual([row[0] for row in rows], [1, 2])

    def test_reformulation_echoes_the_query_and_points_to_mesh(self):
        message = reformulate_suggestion(["heart attack", "sugar diabetes"])
        self.assertTrue(message.startswith("No matches for 'heart attack OR sugar diabetes'."))
        self.assertTrue(message.endswith("the genome://mesh resource lists the vocabulary."))
        self.assertTrue(reformulate_suggestion(None).startswith("No matches for 'your query'."))


class PubMedTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.path = root / "pubmed.sqlite"
        self.enterContext(patch.dict(os.environ, PUBMED_DB=str(self.path)))

    def test_pmid_normalization_preserves_ascii_digits(self):
        for value, expected in ((123, "123"), (" PMID : 00123 ", "00123"),
                                ("pmid123", "123"), ("see PMID 123", None),
                                ("PMID: １２３", None), (None, None)):
            with self.subTest(value=value):
                self.assertEqual(norm_pmid(value), expected)

    def test_missing_corpus_raises_not_found(self):
        with self.assertRaises(NotFound) as result, pubmed():
            self.fail("missing corpus was opened")
        self.assertEqual(result.exception.entity, "pubmed")
        self.assertEqual(result.exception.suggestion, "set $PUBMED_DB to a valid path")

    def test_obsolete_schema_preserves_the_rebuild_error(self):
        for ddl in ("", "CREATE TABLE articles(evidence_tier)",
                    "CREATE TABLE articles(retracted)",
                    "CREATE TABLE articles(evidence_tier, retracted); CREATE TABLE mesh(descriptor)"):
            with self.subTest(ddl=ddl):
                with closing(sqlite3.connect(self.path)) as db:
                    db.executescript(ddl)
                with self.assertRaises(GenoscopeError) as result, pubmed():
                    self.fail("invalid corpus was opened")
                error = result.exception
                self.assertEqual(str(error), "incompatible PubMed corpus schema")
                self.assertEqual(error.entity, "pubmed")
                self.assertEqual(error.suggestion, "rebuild the corpus with pmid_metadata.py")
                self.path.unlink()

    def test_corpus_is_read_only_and_preserves_retraction_states(self):
        with closing(sqlite3.connect(self.path)) as db:
            db.executescript("CREATE TABLE articles(evidence_tier, retracted); "
                             "INSERT INTO articles VALUES (4, NULL), (2, 0), (NULL, 1);")
        with pubmed() as connection:
            rows = connection.execute("SELECT retracted FROM articles ORDER BY rowid")
            for row, expected in zip(rows, (None, False, True), strict=True):
                self.assertIs(row_retracted(row), expected)
            with self.assertRaises(sqlite3.OperationalError):
                connection.execute("DELETE FROM articles")
        with self.assertRaises(sqlite3.ProgrammingError):
            connection.execute("SELECT 1")

    def test_evidence_labels_and_ranking_weights(self):
        self.assertEqual(TIER_LABEL, {
            4: "a meta-analysis, systematic review or guideline",
            3: "a controlled or comparative study",
            2: "a review or case report",
            1: "an untyped paper",
        })
        for tier, label in TIER_LABEL.items():
            self.assertEqual(tier_label(tier), label)
        for tier in (0, 7, "3", 3.0, None):
            self.assertIsNone(tier_label(tier))
        self.assertEqual((BM25_TITLE_W, BM25_ABSTRACT_W), (10.0, 1.0))
