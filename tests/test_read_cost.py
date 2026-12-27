"""Small synthetic database controls for the read-only post-trial verifier."""

from contextlib import closing
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest

from tests import bench_read_cost as oracle


class ReadCostTests(unittest.TestCase):
    n = 132

    def setUp(self):
        self.repo = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.ref = self.repo / "ref"
        self.ref.mkdir()
        for filename in ("GRCh37_chr.fa.gz", "dbsnp_GRCh37_chr.vcf.gz"):
            (self.ref / filename).write_bytes(b"synthetic")
        self.genome = self.repo / "uploads/example/genome.db"
        self.genome.parent.mkdir(parents=True)
        self.db = self.enterContext(closing(sqlite3.connect(self.genome)))

    def write(self, modern=True):
        db = self.db
        identity = ",submitted_id,rsid_status" if modern else ""
        db.execute("CREATE TABLE variants(id INTEGER PRIMARY KEY,chrom,pos,rsid,ref,alt,"
                   f"qual REAL,filter,gt,dp,gq,info{identity})")
        db.execute("CREATE TABLE variant_aliases(rsid,variant_id)")
        db.execute("CREATE TABLE variant_freq(variant_id,ac,an,af,afr_af,amr_af,eas_af,eur_af,sas_af)")
        db.execute("CREATE TABLE meta(key,value)")
        for i, row in enumerate(oracle.variants(self.n, modern), 1):
            db.execute("INSERT INTO variants VALUES (?," + ",".join("?" * len(row)) + ")", (i, *row))
            if row[1] == 5:
                db.execute("INSERT INTO variant_freq VALUES (?,2,8,0.25,NULL,NULL,NULL,NULL,NULL)", (i,))
        stamp = "2026-02-01T12:23:34.012345Z"
        meta = dict(oracle.frequency_meta(self.n), build="GRCh37", total_variants=str(self.n),
                    variants_with_rsid="22", variant_freq_built_at=stamp, genome_summary="done",
                    genome_summary_stats=dict(oracle.summary(self.n, modern), freq_built_at=stamp))
        if modern:
            meta.update(rsid_source="dbSNP", rsid_bundle=oracle.bundle_version(self.ref))
        db.executemany("INSERT INTO meta VALUES (?,?)",
                       ((k, v if isinstance(v, str) else json.dumps(v)) for k, v in meta.items()))
        db.commit()

    def test_isolated_verification_of_entire_snapshot(self):
        self.write()
        before = self.genome.read_bytes()
        observed = oracle.verify_child(self.repo, self.genome, self.n, oracle.B)
        oracle.check_observation(observed, oracle.expected(self.n, oracle.B))
        self.assertEqual(self.genome.read_bytes(), before)
        self.assertEqual(observed["work"]["identity"], "dbSNP")
        with self.assertRaises(ValueError):
            oracle.verify_database(self.genome, self.n, next(iter(oracle.OLD)), self.ref)

    def test_legacy_identity_is_explicitly_unsupported(self):
        self.write(False)
        for revision in oracle.OLD:
            result = oracle.verify_database(self.genome, self.n, revision, self.ref)
            self.assertEqual(result, oracle.expected(self.n, revision))
            self.assertEqual(result["identity"], "unsupported")
        with self.assertRaises(ValueError):
            oracle.verify_database(self.genome, self.n, oracle.B, self.ref)

    def test_done_marker_cannot_replace_bands_stamp_id_or_row_checks(self):
        self.write()
        for fault in (
            "UPDATE meta SET value=json_remove(value,'$.frequency.EUR.snv.common') WHERE key='genome_summary_stats'",
            "UPDATE meta SET value=json_set(value,'$.chroms[0].n',0) WHERE key='genome_summary_stats'",
            "UPDATE meta SET value='2026-01-02T03:04:05.000001Z' WHERE key='variant_freq_built_at'",
            "UPDATE meta SET value='unknown' WHERE key='variant_freq_source'",
            "UPDATE meta SET value='stale' WHERE key='rsid_bundle'",
            "UPDATE variants SET submitted_id='rs123' WHERE pos=15 AND chrom='chr2'",
            "UPDATE variants SET rsid='rs123' WHERE pos=15 AND chrom='chr2'",
            "UPDATE variants SET pos=15 WHERE pos=20 AND chrom='chr2'",
            "DELETE FROM variant_freq WHERE variant_id=1",
            "UPDATE variant_freq SET af=0.5",
        ):
            with self.subTest(fault=fault):
                self.db.execute(fault)
                self.db.commit()
                with self.assertRaises(ValueError):
                    oracle.verify_database(self.genome, self.n, oracle.B, self.ref)
                self.db.executescript("DROP TABLE variants; DROP TABLE variant_aliases; "
                                      "DROP TABLE variant_freq; DROP TABLE meta;")
                self.write()
