"""Hermetic tests for polygenic_scores + genome://prs/topics ([[prs-scoring]]).

Fixtures build prs.db from the SAME `build_prs_models.SCHEMA` the production builder
uses (no hand-rolled DDL — shape parity is asserted in test_schema_parity), point the
server at it via PRS_DB/GENOME_DB, and exercise the tool, the resource, and both build
scripts end to end. Stdlib only (unittest).
"""

from __future__ import annotations

import asyncio
import json
import math
import os
import sqlite3
import tempfile
import unittest

import build_prs_distributions
import build_prs_models
from mcp_server.resources import prs_topics_resource
from mcp_server.schemas import ErrorOut, PrsOut
from mcp_server.tools import polygenic_scores


def run(coro):
    return asyncio.run(coro)


def _build_genome(path):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
            rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
            dp INTEGER, gq INTEGER, info TEXT);
        CREATE INDEX idx_pos ON variants(chrom,pos);
    """)
    c.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,filter,gt) "
                  "VALUES (?,?,?,?,?,?,?)", [
        ("1", 100, "rs1", "A", "G", "PASS", "1/1"),   # G/G
        ("1", 200, "rs2", "C", "T", "PASS", "0/1"),   # C/T
        ("1", 300, "rs3", "A", "T", "PASS", "0/0"),   # A/A (palindromic)
        ("2", 100, "rs4", "C", "G", "PASS", "1/1"),   # G/G
    ])
    c.commit(); c.close()


def _build_prs(path):
    """prs.db via the shared SCHEMA + direct inserts (full control over the numbers)."""
    c = sqlite3.connect(path)
    build_prs_models.create_schema(c)
    c.executemany("INSERT INTO prs_scores VALUES (?,?,?,?,?,?,?)", [
        ("PGS_BETA", "Coronary artery disease", "EFO_0001645", "beta", 3, "GRCh37", None),
        ("PGS_OR", "Type 2 diabetes", "EFO_0001360", "OR", 1, "GRCh37", None),
        ("PGS_PAL", "Palindrome trait", "EFO_9", "beta", 1, "GRCh37", None),
        ("PGS_FLIP", "Flip trait", "EFO_8", "beta", 1, "GRCh37", None),
    ])
    c.executemany("INSERT INTO prs_score_topics VALUES (?,?)", [
        ("PGS_BETA", "Cardiovascular disease"),
        ("PGS_OR", "Metabolic disorder"),
    ])
    c.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?)", [
        # PGS_BETA: G/G dosage2*1.0 + C/T dosage1*0.5 + (1,999) missing -> impute 2*0.1
        ("PGS_BETA", "1", 100, "G", "A", 1.0, 0.2),
        ("PGS_BETA", "1", 200, "T", "C", 0.5, 0.3),
        ("PGS_BETA", "1", 999, "A", "G", 2.0, 0.1),   # not in genome -> mean-imputed
        # PGS_OR: G/G dosage2, weight 2.0 summed in log space
        ("PGS_OR", "2", 100, "G", "C", 2.0, 0.5),
        # PGS_PAL: A/T palindromic, user A/A dosage2
        ("PGS_PAL", "1", 300, "A", "T", 1.0, 0.3),
        # PGS_FLIP: effect C other T, user G/G -> opposite strand, dosage2
        ("PGS_FLIP", "1", 100, "C", "T", 1.0, 0.2),
    ])
    # EUR reference distribution for PGS_BETA only (lattice 0..9, n=10).
    c.execute("INSERT INTO prs_distributions VALUES (?,?,?,?,?)",
              ("PGS_BETA", "EUR", json.dumps([0, 1, 2, 3, 4, 5, 6, 7, 8, 9]), "1000G", 10))
    c.commit(); c.close()


class PrsToolTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.genome = os.path.join(cls.tmp, "genome.db")
        cls.prs = os.path.join(cls.tmp, "prs.db")
        _build_genome(cls.genome)
        _build_prs(cls.prs)
        cls._prev = {k: os.environ.get(k) for k in ("GENOME_DB", "PRS_DB")}
        os.environ["GENOME_DB"] = cls.genome
        os.environ["PRS_DB"] = cls.prs

    @classmethod
    def tearDownClass(cls):
        for k, v in cls._prev.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

    def test_raw_score_beta_with_imputation_and_percentile(self):
        out = run(polygenic_scores(score_id="PGS_BETA", min_coverage=0.0,
                                   population="EUR"))
        self.assertIsInstance(out, PrsOut)
        self.assertEqual(out.total_matches, 1)
        f = out.factors[0]
        # 1.0*2 + 0.5*1 + 2.0*(2*0.1 imputed) = 2 + 0.5 + 0.4
        self.assertAlmostEqual(f.raw_score, 2.9, places=6)
        self.assertEqual((f.variants_used, f.variants_mapped, f.variants_total), (2, 3, 3))
        self.assertAlmostEqual(f.coverage, round(2 / 3, 4), places=4)
        # bisect_right([0..9], 2.9) = 3 -> 30.0
        self.assertEqual(f.percentile, 30.0)
        self.assertEqual(f.reference_population, "EUR")
        self.assertIn("low_coverage", f.caveats)          # 0.667 < 0.95
        self.assertNotIn("no_reference_distribution", f.caveats)

    def test_or_weights_summed_in_log_space(self):
        out = run(polygenic_scores(score_id="PGS_OR", min_coverage=0.0))
        f = out.factors[0]
        self.assertAlmostEqual(f.raw_score, round(math.log(2.0) * 2, 6), places=6)
        self.assertEqual(f.coverage, 1.0)
        self.assertIsNone(f.percentile)
        self.assertIn("no_reference_distribution", f.caveats)

    def test_palindromic_flagged(self):
        f = run(polygenic_scores(score_id="PGS_PAL", min_coverage=0.0)).factors[0]
        self.assertAlmostEqual(f.raw_score, 2.0, places=6)
        self.assertIn("palindromic", f.caveats)

    def test_strand_flip_dosage(self):
        f = run(polygenic_scores(score_id="PGS_FLIP", min_coverage=0.0)).factors[0]
        self.assertAlmostEqual(f.raw_score, 2.0, places=6)  # G/G on opposite strand = 2

    def test_min_coverage_drops_low_coverage_score(self):
        # default min_coverage=0.9; PGS_BETA coverage 0.667 -> dropped entirely
        out = run(polygenic_scores(score_id="PGS_BETA"))
        self.assertEqual(out.total_matches, 0)

    def test_topics_membership_filter(self):
        out = run(polygenic_scores(topics=["Cardiovascular disease"], min_coverage=0.0))
        self.assertEqual([f.score_id for f in out.factors], ["PGS_BETA"])

    def test_unknown_topic_is_structured_error_naming_resource(self):
        e = run(polygenic_scores(topics=["Nonexistent"]))
        self.assertIsInstance(e, ErrorOut)
        self.assertIn("genome://prs/topics", (e.suggestion or ""))
        self.assertIn("Cardiovascular disease", (e.suggestion or ""))

    def test_default_ordering_percentile_then_coverage(self):
        out = run(polygenic_scores(min_coverage=0.0, population="EUR"))
        self.assertEqual(out.total_matches, 4)
        self.assertEqual(out.factors[0].score_id, "PGS_BETA")     # only one with a pct
        self.assertIsNotNone(out.factors[0].percentile)
        self.assertTrue(all(f.percentile is None for f in out.factors[1:]))
        # null block is score_id-stable (coverage all equal): FLIP, OR, PAL
        self.assertEqual([f.score_id for f in out.factors[1:]],
                         ["PGS_FLIP", "PGS_OR", "PGS_PAL"])

    def test_pagination_is_stable(self):
        a = run(polygenic_scores(min_coverage=0.0, population="EUR", limit=2, offset=0))
        b = run(polygenic_scores(min_coverage=0.0, population="EUR", limit=2, offset=2))
        self.assertEqual(a.total_matches, 4)
        ids = [f.score_id for f in a.factors] + [f.score_id for f in b.factors]
        self.assertEqual(len(set(ids)), 4)   # no overlap, full coverage across pages

    def test_topics_resource(self):
        payload = json.loads(run(prs_topics_resource()))
        self.assertEqual(payload["total"], 2)
        labels = {t["topic"]: t for t in payload["topics"]}
        self.assertIn("Cardiovascular disease", labels)
        self.assertEqual(labels["Cardiovascular disease"]["score_count"], 1)
        self.assertIn("Coronary artery disease",
                      labels["Cardiovascular disease"]["example_traits"])

    def test_missing_prs_source_is_structured_error(self):
        prev = os.environ["PRS_DB"]
        os.environ["PRS_DB"] = os.path.join(self.tmp, "nope.db")
        try:
            e = run(polygenic_scores())
            self.assertIsInstance(e, ErrorOut)
            self.assertEqual(e.error_type, "not_found")
        finally:
            os.environ["PRS_DB"] = prev


# PGS Catalog scoring-file fixture (header + harmonised columns).
_SCOREFILE = """\
###PGS CATALOG SCORING FILE
#pgs_id=PGS_TEST
#trait_reported=Coronary artery disease
#trait_efo=EFO_0001645
#genome_build=GRCh37
#variants_number=3
#weight_type=beta
rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect\thm_chr\thm_pos
rs1\t1\t100\tG\tA\t1.0\t0.2\t1\t100
rs2\t1\t200\tT\tC\t0.5\t0.3\t1\t200
rs3\t1\t999\tA\tG\t2.0\t0.1\t1\t999
"""

_SKIP_SCOREFILE = """\
#pgs_id=PGS_SKIP
#trait_efo=EFO_X
#weight_type=NR
#variants_number=1
rsID\thm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight
rs9\t1\t100\tG\tA\t1.0
"""

_VCF = """\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4
1\t100\trs1\tA\tG\t.\t.\t.\tGT\t1|1\t0|1\t0|0\t1|1
1\t200\trs2\tC\tT\t.\t.\t.\tGT\t0|1\t0|0\t1|1\t0|1
"""

_SAMPLES = "sample\tpop\tsuper_pop\tgender\nS1\tGBR\tEUR\tm\nS2\tGBR\tEUR\tf\n" \
           "S3\tYRI\tAFR\tm\nS4\tYRI\tAFR\tf\n"


class PrsBuildTests(unittest.TestCase):
    def _scores_dir(self, tmp):
        d = os.path.join(tmp, "scores"); os.makedirs(d)
        with open(os.path.join(d, "PGS_TEST.txt"), "w") as fh:
            fh.write(_SCOREFILE)
        with open(os.path.join(d, "PGS_SKIP.txt"), "w") as fh:
            fh.write(_SKIP_SCOREFILE)
        cats = os.path.join(tmp, "cats.json")
        with open(cats, "w") as fh:
            json.dump({"EFO_0001645": ["Cardiovascular disease"]}, fh)
        return d, cats

    def test_schema_parity_ingest_vs_create_schema(self):
        with tempfile.TemporaryDirectory() as tmp:
            d, cats = self._scores_dir(tmp)
            ingested = os.path.join(tmp, "ingested.db")
            build_prs_models.main(["--scores-dir", d, "--categories", cats,
                                   "-o", ingested])
            bare = os.path.join(tmp, "bare.db")
            conn = sqlite3.connect(bare); build_prs_models.create_schema(conn)
            conn.commit(); conn.close()

            def info(db):
                c = sqlite3.connect(db)
                out = {t: c.execute(f"PRAGMA table_info({t})").fetchall()
                       for t in ("prs_scores", "prs_score_topics", "prs_models",
                                 "prs_distributions")}
                c.close(); return out
            self.assertEqual(info(ingested), info(bare))

    def test_build_skips_bad_weight_type(self):
        with tempfile.TemporaryDirectory() as tmp:
            d, cats = self._scores_dir(tmp)
            db = os.path.join(tmp, "prs.db")
            build_prs_models.main(["--scores-dir", d, "--categories", cats, "-o", db])
            c = sqlite3.connect(db)
            ids = [r[0] for r in c.execute("SELECT score_id FROM prs_scores")]
            c.close()
            self.assertEqual(ids, ["PGS_TEST"])      # PGS_SKIP (weight_type=NR) dropped

    def test_end_to_end_build_and_query(self):
        with tempfile.TemporaryDirectory() as tmp:
            d, cats = self._scores_dir(tmp)
            db = os.path.join(tmp, "prs.db")
            build_prs_models.main(["--scores-dir", d, "--categories", cats, "-o", db])
            vcf = os.path.join(tmp, "panel.vcf")
            with open(vcf, "w") as fh:
                fh.write(_VCF)
            samples = os.path.join(tmp, "s.panel")
            with open(samples, "w") as fh:
                fh.write(_SAMPLES)
            build_prs_distributions.main(["--prs-db", db, "--panel", vcf,
                                          "--samples", samples])
            c = sqlite3.connect(db)
            pops = sorted(r[0] for r in c.execute(
                "SELECT reference_population FROM prs_distributions WHERE score_id='PGS_TEST'"))
            c.close()
            self.assertEqual(pops, ["AFR", "EUR"])    # both superpops built

            genome = os.path.join(tmp, "genome.db"); _build_genome(genome)
            prev_g, prev_p = os.environ.get("GENOME_DB"), os.environ.get("PRS_DB")
            os.environ["GENOME_DB"], os.environ["PRS_DB"] = genome, db
            try:
                out = run(polygenic_scores(score_id="PGS_TEST", min_coverage=0.0,
                                           population="EUR"))
                f = out.factors[0]
                self.assertAlmostEqual(f.raw_score, 2.9, places=6)
                self.assertEqual(f.reference_population, "EUR")
                self.assertIsNotNone(f.percentile)
                self.assertEqual(f.topics, ["Cardiovascular disease"])
            finally:
                for k, v in (("GENOME_DB", prev_g), ("PRS_DB", prev_p)):
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v


if __name__ == "__main__":
    unittest.main()
