"""Schema checks shared by builders and live database readers."""

import sqlite3
import unittest

from mcp_server.sqlite_checks import has_columns, has_table


class SchemaTests(unittest.TestCase):
    def setUp(self):
        self.db = sqlite3.connect(":memory:")
        self.addCleanup(self.db.close)
        self.db.execute("CREATE TABLE calls (chrom TEXT, pos INTEGER)")
        self.db.execute("CREATE VIEW sites AS SELECT * FROM calls")

    def test_table_check_preserves_row_factory_and_excludes_views(self):
        for factory in (None, sqlite3.Row):
            with self.subTest(factory=factory):
                self.db.row_factory = factory
                self.assertTrue(has_table(self.db, "calls"))
                self.assertFalse(has_table(self.db, "sites"))
                self.assertFalse(has_table(self.db, "absent"))
                self.assertIs(self.db.row_factory, factory)

    def test_columns_require_a_table_and_every_requested_name(self):
        self.db.row_factory = sqlite3.Row
        self.assertTrue(has_columns(self.db, "calls", "pos", "chrom"))
        self.assertFalse(has_columns(self.db, "calls", "chrom", "missing"))
        self.assertFalse(has_columns(self.db, "absent"))
        self.assertIs(self.db.row_factory, sqlite3.Row)
