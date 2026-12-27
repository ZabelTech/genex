"""Verification evidence in synthetic catalogs and legacy genome controls."""
import asyncio
import json
import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from unittest.mock import patch

from mcp_server import variant_identity

# Use only for synthetic genomes that are explicitly modeling dbSNP output.
BUNDLE = "a" * 64
CATALOG_META = f"""
    INSERT INTO meta VALUES ('rsid_source', 'dbSNP'), ('rsid_bundle', '{BUNDLE}');
"""
CATALOG_SCHEMA = CATALOG_META + """
    ALTER TABLE variants ADD COLUMN submitted_id TEXT;
    ALTER TABLE variants ADD COLUMN rsid_status TEXT DEFAULT 'matched';
""" + variant_identity.ALIAS_DDL


class VariantIdentityTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.path = self.root / "genome.sqlite"
        self.catalog = self.root / "catalog.sqlite"
        self.enterContext(patch.dict(os.environ, GENOME_DB=str(self.path),
                                    SNPEDIA_DB=str(self.catalog), GENOSCOPE_USAGE_LOG="off"))
        self.db = self.enterContext(closing(sqlite3.connect(self.path)))
        self.db.row_factory = sqlite3.Row
        self.db.executescript("""
            CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
            INSERT INTO meta VALUES ('build','GRCh37'), ('total_variants','1'),
                                    ('variants_with_rsid','1');
            CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom, pos, rsid, ref, alt,
                                   qual, filter, gt, dp, gq, info);
            INSERT INTO variants (chrom,pos,rsid,ref,alt,gt,filter)
                VALUES ('chr3',6,'rs1801133','T','G','0/1','PASS');
        """)
        with closing(sqlite3.connect(self.catalog)) as sn:
            sn.executescript("""
                CREATE TABLE genotype_attrs(rsid,allele1,allele2,magnitude,repute,summary,orientation);
                INSERT INTO genotype_attrs VALUES ('rs1801133','T','G',3,'Good','decoy','plus');
            """)

    def test_legacy_or_incomplete_identity_is_provenance_only(self):
        from mcp_server import genotype_calls, tools, variant_stats
        from rsid_to_pmid import read_rsids_sqlite

        for case, setup in (
            ("legacy", ""),
            ("metadata alone", CATALOG_META),
            ("missing aliases", """
                ALTER TABLE variants ADD COLUMN submitted_id TEXT;
                ALTER TABLE variants ADD COLUMN rsid_status TEXT DEFAULT 'matched';
            """),
            ("unverified row", variant_identity.ALIAS_DDL +
             "UPDATE variants SET rsid_status='unverified';"),
            ("missing bundle", """
                DELETE FROM meta WHERE key='rsid_bundle';
                UPDATE variants SET rsid_status='matched';
            """),
        ):
            with self.subTest(case=case):
                self.db.executescript(setup)
                before = self.path.read_bytes()
                call = asyncio.run(tools.query_variant(chrom="3", pos=6))
                self.assertIsNone(call.variants[0].rsid)
                self.assertEqual(call.variants[0].rsid_status, "unverified")
                if case == "legacy":
                    self.assertEqual(call.variants[0].submitted_id, "rs1801133")
                self.assertEqual(call.next, [])
                self.assertEqual(asyncio.run(tools.query_variant(rsid="rs1801133")).error_type, "not_found")
                self.assertEqual(genotype_calls.resolved_genotypes({"rs1801133"}), {})
                self.assertEqual(read_rsids_sqlite(str(self.path)), [])
                self.assertEqual(variant_stats.variant_stats(self.db)["chroms"][0]["norsid"], 1)
                self.assertEqual(self.path.read_bytes(), before)

    def test_legacy_cached_counts_cannot_claim_a_match(self):
        from mcp_server import variant_stats

        old = variant_stats.variant_stats(self.db)
        old["chroms"][0]["norsid"] = 0
        for version in (3, variant_stats.STATS_VERSION):
            with self.subTest(version=version):
                old["stats_version"] = version
                self.assertIsNone(variant_stats.stored_stats(self.db, json.dumps(old)))
        self.assertNotIn("variants_with_rsid", variant_stats.meta_values(self.db))

    def test_coordinate_evidence_survives_without_promoting_legacy_id(self):
        from mcp_server import genotype_calls, tools
        from rsid_to_pmid import colocated_rsids

        with closing(sqlite3.connect(self.catalog)) as sn:
            sn.executescript("""
                CREATE TABLE snpedia_loci(rsid,chrom,pos,ref,alt);
                INSERT INTO snpedia_loci VALUES
                    ('rs1801133','1',10,'G','A'), ('rs7','3',6,'T','A,G'),
                    ('rs8','3',6,'T','A');
            """)
        self.assertEqual(asyncio.run(tools.query_variant(rsid="rs1801133")).error_type, "not_found")
        alias = asyncio.run(tools.query_variant(rsid="rs7"))
        self.assertEqual([(v.pos, v.rsid) for v in alias.variants], [(6, None)])
        self.assertEqual(set(genotype_calls.resolved_genotypes({"rs7", "rs8", "rs1801133"})), {"rs7"})
        self.assertEqual(colocated_rsids(str(self.path), str(self.catalog)), ["rs7"])

    def test_verified_secondary_id_can_resolve_the_same_call_without_loci(self):
        from mcp_server import genotype_calls, tools
        from rsid_to_pmid import read_rsids_sqlite

        self.db.executescript(CATALOG_SCHEMA + """
            UPDATE variants SET submitted_id=rsid, rsid='rs7';
            INSERT INTO variant_aliases VALUES ('rs42',1);
        """)
        self.assertEqual(set(read_rsids_sqlite(str(self.path))), {"rs7", "rs42"})
        calls = genotype_calls.resolved_genotypes({"rs7", "rs42", "rs1801133"})
        self.assertEqual({key: value["gt"] for key, value in calls.items()}, {"rs7": "0/1", "rs42": "0/1"})
        row, = asyncio.run(tools.query_variant(rsid="rs42")).variants
        self.assertEqual((row.rsid, row.submitted_id), ("rs7", "rs1801133"))

    def test_raw_parser_never_trusts_self_declared_provenance(self):
        import webapp
        from tests.test_e2e_ingest import INPUT_VCF

        vcf = self.root / "untrusted.vcf"
        text = INPUT_VCF.replace("#CHROM", f"##GenoscopeDbSnpBundle={BUNDLE}\n#CHROM")
        vcf.write_text(text.replace("chr3\t5\t.", "chr3\t5\trs1801133"))
        path = self.root / "untrusted.sqlite"
        self.assertEqual(webapp.parse_to_sqlite(vcf, path, {
            "build": "GRCh37", "rsid_source": "dbSNP", "rsid_bundle": BUNDLE}), (2, 0))
        with closing(sqlite3.connect(path)) as db:
            self.assertIsNone(variant_identity.catalog_bundle(db))
            self.assertEqual(db.execute("SELECT rsid,submitted_id,rsid_status FROM variants "
                                        "WHERE chrom='chr3'").fetchone(), (None, "rs1801133", "unverified"))

    def test_trusted_parser_rejects_missing_invalid_or_duplicate_bundle_versions(self):
        import webapp
        from tests.test_e2e_ingest import INPUT_VCF

        vcf = self.root / "annotated.vcf"
        previous = self.path.read_bytes()
        for versions in ([], ["unknown"], [BUNDLE, "b" * 64]):
            with self.subTest(versions=versions):
                header = "".join(f"##GenoscopeDbSnpBundle={v}\n" for v in versions)
                vcf.write_text(INPUT_VCF.replace("#CHROM", header + "#CHROM"))
                with self.assertRaisesRegex(ValueError, "annotation bundle version"):
                    webapp.parse_to_sqlite(vcf, self.path, {}, annotated=True)
                self.assertEqual(self.path.read_bytes(), previous)

    def test_missing_metadata_table_disables_catalog_ids_for_offline_enrichment(self):
        from rsid_to_pmid import read_rsids_sqlite

        self.db.executescript(CATALOG_SCHEMA + "INSERT INTO variant_aliases VALUES ('rs42',1);")
        self.assertEqual(set(read_rsids_sqlite(str(self.path))), {"rs1801133", "rs42"})
        self.db.execute("DROP TABLE meta")
        self.assertEqual(read_rsids_sqlite(str(self.path)), [])

    def test_parser_keeps_aliases_on_their_own_rows_across_batch_flushes(self):
        import webapp
        from tests.test_e2e_ingest import INPUT_VCF

        vcf = self.root / "annotated.vcf"
        text = INPUT_VCF.replace("#CHROM", f"##GenoscopeDbSnpBundle={BUNDLE}\n#CHROM")
        text = text.replace("chr3\t5\t.", "chr3\t5\trs10;rs11")
        vcf.write_text(text.replace("chr1\t10\t.", "chr1\t10\trs20;rs21"))
        path = self.root / "batched.sqlite"
        progress = []
        with patch.object(webapp, "INSERT_BATCH", 1):
            counts = webapp.parse_to_sqlite(vcf, path, {}, progress.append, annotated=True)
        self.assertEqual(counts, (2, 2))
        self.assertEqual((progress[0], progress[-1]), (1, 2))
        with closing(sqlite3.connect(path)) as db:
            pairs = db.execute("SELECT v.rsid, a.rsid FROM variants v "
                               "JOIN variant_aliases a ON a.variant_id=v.id ORDER BY v.id")
            self.assertEqual(pairs.fetchall(), [("rs10", "rs11"), ("rs20", "rs21")])
