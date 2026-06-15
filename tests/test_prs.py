"""Hermetic tests for polygenic_scores + genome://prs/topics ([[prs-scoring]]).

Fixtures build prs.db from the SAME `build_prs_models.SCHEMA` the production builder
uses (no hand-rolled DDL — shape parity is asserted in test_schema_parity), point the
server at it via PRS_DB/GENOME_DB, and exercise the tool, the resource, and both build
scripts end to end. Stdlib only (unittest).
"""

from __future__ import annotations

import asyncio
import gzip
import json
import math
import os
import shutil
import sqlite3
import subprocess
import tempfile
import unittest

import build_prs_distributions
import build_prs_models
import build_prs_precomputed
from mcp_server.resources import prs_topics_resource
from mcp_server.schemas import ErrorOut, PrsOut
from mcp_server.tools import polygenic_scores


def run(coro):
    return asyncio.run(coro)


def _precompute(genome, prs):
    """Seed the genome DB's prs_precomputed table — the tool reads raw scores from there,
    so every fixture that queries must run this after building the genome + prs.db."""
    build_prs_precomputed.main(["--genome", genome, "--prs", prs])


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
    c.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)", [
        # PGS_BETA: G/G dosage2*1.0 + C/T dosage1*0.5 + (1,999) missing -> impute 2*0.1.
        # (1,999) has ref_allele=NULL (not in any panel) so it stays imputed, not hom-ref.
        ("PGS_BETA", "1", 100, "G", "A", 1.0, 0.2, "A"),
        ("PGS_BETA", "1", 200, "T", "C", 0.5, 0.3, "C"),
        ("PGS_BETA", "1", 999, "A", "G", 2.0, 0.1, None),  # not in panel -> mean-imputed
        # PGS_OR: G/G dosage2, weight 2.0 summed in log space
        ("PGS_OR", "2", 100, "G", "C", 2.0, 0.5, "C"),
        # PGS_PAL: A/T palindromic, user A/A dosage2
        ("PGS_PAL", "1", 300, "A", "T", 1.0, 0.3, "A"),
        # PGS_FLIP: effect C other T, user G/G -> opposite strand, dosage2
        ("PGS_FLIP", "1", 100, "C", "T", 1.0, 0.2, "A"),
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
        _precompute(cls.genome, cls.prs)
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

    def test_trait_matches_label_or_efo(self):
        """`trait` must match the human trait_reported label (case-insensitive substring),
        not only the exact trait_efo id — clients rarely know the catalog's ontology id
        (e.g. height is OBA_VT0001253, not EFO_0004339), so a plain word must work."""
        out = run(polygenic_scores(trait="coronary", min_coverage=0.0))   # label substring
        self.assertEqual([f.score_id for f in out.factors], ["PGS_BETA"])
        out = run(polygenic_scores(trait="EFO_0001360", min_coverage=0.0))  # exact efo id
        self.assertEqual([f.score_id for f in out.factors], ["PGS_OR"])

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
                      labels["Cardiovascular disease"]["traits"])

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

    def test_incremental_ingest_resumes_and_defers_partial_files(self):
        """--incremental adds new scores without rebuilding, never re-ingests one already
        present, and DEFERS an unreadable (mid-download) file instead of crashing — the
        property that lets ingest run while files are still downloading. --manifest gates
        completion (exit 3 until every expected score is in)."""
        with tempfile.TemporaryDirectory() as tmp:
            d = os.path.join(tmp, "scores"); os.makedirs(d)
            db = os.path.join(tmp, "prs.db")
            cats = os.path.join(tmp, "cats.json")
            with open(cats, "w") as fh:
                json.dump({"EFO_0001645": ["Cardiovascular disease"]}, fh)

            def run(*extra):
                return build_prs_models.main(["--scores-dir", d, "--categories", cats,
                                              "-o", db, "--incremental", *extra])

            def ids():
                c = sqlite3.connect(db)
                out = sorted(r[0] for r in c.execute("SELECT score_id FROM prs_scores"))
                c.close(); return out

            def nrows(sid):
                c = sqlite3.connect(db)
                n = c.execute("SELECT COUNT(*) FROM prs_models WHERE score_id=?",
                              (sid,)).fetchone()[0]
                c.close(); return n

            # pass 1: empty DB -> ingests PGS_TEST
            with open(os.path.join(d, "PGS_TEST.txt"), "w") as fh:
                fh.write(_SCOREFILE)
            self.assertEqual(run(), 0)
            self.assertEqual(ids(), ["PGS_TEST"])
            rows1 = nrows("PGS_TEST")

            # add a second valid score + a partial download (invalid gzip)
            with open(os.path.join(d, "PGS_TWO.txt"), "w") as fh:
                fh.write(_SCOREFILE.replace("PGS_TEST", "PGS_TWO"))
            with open(os.path.join(d, "PGS_PART.txt.gz"), "wb") as fh:
                fh.write(b"a partial download, not valid gzip yet")
            # pass 2: adds PGS_TWO, defers PGS_PART (no crash), leaves PGS_TEST untouched
            self.assertEqual(run(), 0)
            self.assertEqual(ids(), ["PGS_TEST", "PGS_TWO"])
            self.assertEqual(nrows("PGS_TEST"), rows1)   # not re-ingested / duplicated

            # manifest gate: PGS_PART still missing -> fail loud
            man = os.path.join(tmp, "manifest.txt")
            with open(man, "w") as fh:
                fh.write("PGS_TEST\nPGS_TWO\nPGS_PART\n")
            self.assertEqual(run("--manifest", man), 3)

            # "download finishes": replace the partial with a real gzipped file
            with open(os.path.join(d, "PGS_PART.txt.gz"), "wb") as fh:
                fh.write(gzip.compress(_SCOREFILE.replace("PGS_TEST", "PGS_PART").encode()))
            self.assertEqual(run("--manifest", man), 0)  # all three present -> complete
            self.assertEqual(ids(), ["PGS_PART", "PGS_TEST", "PGS_TWO"])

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
            _precompute(genome, db)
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


    def test_uncalled_panel_site_scored_as_homref(self):
        """A model site that is in the reference panel but has NO call in this
        variant-only genome must be scored as homozygous-reference (dosage from the
        panel REF), NOT mean-imputed. The decisive case: when the effect allele IS the
        reference, hom-ref is dosage 2 — imputing it (2*freq=0.1 here) would silently
        drop a real, large contribution and push the score off the panel distribution.
        Drives the real builders so build_prs_distributions populates ref_allele."""
        scorefile = (
            "###PGS CATALOG SCORING FILE\n#pgs_id=PGS_HR\n"
            "#trait_reported=Homref trait\n#trait_efo=EFO_HR\n#genome_build=GRCh37\n"
            "#variants_number=1\n#weight_type=beta\n"
            "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\t"
            "effect_weight\tallelefrequency_effect\thm_chr\thm_pos\n"
            # effect_allele A == panel REF below; freq 0.05 so an impute would give 0.1
            "rsZ\t1\t777\tA\tG\t1.0\t0.05\t1\t777\n")
        # panel carries an explicit row at 1:777 (REF=A) -> ref_allele=A; the genome
        # (_build_genome) has no call there -> hom-ref.
        vcf = ("##fileformat=VCFv4.2\n"
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n"
               "1\t777\trsZ\tA\tG\t.\t.\t.\tGT\t1|1\t0|1\t0|0\t1|1\n")
        with tempfile.TemporaryDirectory() as tmp:
            d = os.path.join(tmp, "scores"); os.makedirs(d)
            with open(os.path.join(d, "PGS_HR.txt"), "w") as fh:
                fh.write(scorefile)
            cats = os.path.join(tmp, "cats.json")
            with open(cats, "w") as fh:
                json.dump({}, fh)
            db = os.path.join(tmp, "prs.db")
            build_prs_models.main(["--scores-dir", d, "--categories", cats, "-o", db])
            vcf_path = os.path.join(tmp, "panel.vcf")
            with open(vcf_path, "w") as fh:
                fh.write(vcf)
            samples = os.path.join(tmp, "s.panel")
            with open(samples, "w") as fh:
                fh.write(_SAMPLES)
            build_prs_distributions.main(["--prs-db", db, "--panel", vcf_path,
                                          "--samples", samples])
            c = sqlite3.connect(db)
            ref = c.execute("SELECT ref_allele FROM prs_models "
                            "WHERE score_id='PGS_HR' AND pos=777").fetchone()[0]
            c.close()
            self.assertEqual(ref, "A")   # populated from the panel

            genome = os.path.join(tmp, "genome.db"); _build_genome(genome)
            _precompute(genome, db)
            prev_g, prev_p = os.environ.get("GENOME_DB"), os.environ.get("PRS_DB")
            os.environ["GENOME_DB"], os.environ["PRS_DB"] = genome, db
            try:
                f = run(polygenic_scores(score_id="PGS_HR", min_coverage=0.0)).factors[0]
                self.assertAlmostEqual(f.raw_score, 2.0, places=6)  # hom-ref dosage 2, NOT 0.1
                self.assertEqual(f.variants_used, 1)                # observed, not imputed
                self.assertEqual(f.coverage, 1.0)
            finally:
                for k, v in (("GENOME_DB", prev_g), ("PRS_DB", prev_p)):
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v


    def test_log_or_score_ingested_and_summed_directly(self):
        """A `log(OR)` score must be INGESTED (not skipped like NR) and its weights
        summed DIRECTLY — the effect_weight column is already log-space, so applying
        log() again (the bare-OR/HR path) would be wrong. Genome is G/G at 1:100
        (dosage 2), weight 0.7 -> raw 1.4; a double-log would give log(0.7)*2=-0.71."""
        scorefile = (
            "###PGS CATALOG SCORING FILE\n#pgs_id=PGS_LOGOR\n"
            "#trait_reported=Coronary artery disease\n#trait_efo=EFO_0001645\n"
            "#genome_build=GRCh37\n#variants_number=1\n#weight_type=log(OR)\n"
            "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\t"
            "effect_weight\tOR\thm_chr\thm_pos\n"
            "rs1\t1\t100\tG\tA\t0.7\t2.0138\t1\t100\n")
        with tempfile.TemporaryDirectory() as tmp:
            d = os.path.join(tmp, "scores"); os.makedirs(d)
            with open(os.path.join(d, "PGS_LOGOR.txt"), "w") as fh:
                fh.write(scorefile)
            cats = os.path.join(tmp, "cats.json")
            with open(cats, "w") as fh:
                json.dump({"EFO_0001645": ["Cardiovascular disease"]}, fh)
            db = os.path.join(tmp, "prs.db")
            r = build_prs_models.main(["--scores-dir", d, "--categories", cats, "-o", db])
            c = sqlite3.connect(db)
            ids = [x[0] for x in c.execute("SELECT score_id FROM prs_scores")]
            c.close()
            self.assertEqual(ids, ["PGS_LOGOR"])     # ingested, not skipped

            genome = os.path.join(tmp, "genome.db"); _build_genome(genome)
            _precompute(genome, db)
            prev_g, prev_p = os.environ.get("GENOME_DB"), os.environ.get("PRS_DB")
            os.environ["GENOME_DB"], os.environ["PRS_DB"] = genome, db
            try:
                f = run(polygenic_scores(score_id="PGS_LOGOR",
                                         min_coverage=0.0)).factors[0]
                self.assertEqual(f.weight_type, "log(OR)")
                self.assertAlmostEqual(f.raw_score, 1.4, places=6)  # direct sum, not log()
                self.assertEqual(f.variants_used, 1)
            finally:
                for k, v in (("GENOME_DB", prev_g), ("PRS_DB", prev_p)):
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v


    def test_weight_type_case_insensitive(self):
        """Catalog header casing is inconsistent ('BETA' vs 'beta'); the builder must
        accept it and store the canonical lowercase token, else real scores get dropped."""
        sf = _SCOREFILE.replace("#weight_type=beta", "#weight_type=BETA").replace(
            "PGS_TEST", "PGS_UPPER")
        with tempfile.TemporaryDirectory() as tmp:
            d = os.path.join(tmp, "scores"); os.makedirs(d)
            with open(os.path.join(d, "PGS_UPPER.txt"), "w") as fh:
                fh.write(sf)
            cats = os.path.join(tmp, "c.json")
            with open(cats, "w") as fh:
                json.dump({}, fh)
            db = os.path.join(tmp, "prs.db")
            build_prs_models.main(["--scores-dir", d, "--categories", cats, "-o", db])
            c = sqlite3.connect(db)
            row = c.execute("SELECT weight_type FROM prs_scores WHERE score_id='PGS_UPPER'"
                            ).fetchone()
            c.close()
            self.assertEqual(row, ("beta",))   # ingested, canonicalised

    def test_score_models_callable_distinguishes_homref_from_no_coverage(self):
        """The calibration fix: with a callable_regions track, an uncalled in-panel site
        in a NO-COVERAGE interval is mean-imputed (no data), not asserted hom-ref; a
        CALLABLE interval keeps the hom-ref assertion; and with NO track behaviour is
        unchanged (hom-ref). Site 1:777 effect=A=ref, freq 0.05 -> hom-ref dosage 2 (raw
        2.0) vs mean-impute 2*0.05 (raw 0.1)."""
        from mcp_server.tools import _score_models, _build_callable_lookup
        model = [{"chrom": "1", "pos": 777, "effect_allele": "A", "other_allele": "G",
                  "weight": 1.0, "effect_allele_freq": 0.05, "ref_allele": "A"}]
        by_pos = {}  # genome has no call at 1:777

        raw, used, _, _, _ = _score_models(model, by_pos, "beta",None)   # no track
        self.assertAlmostEqual(raw, 2.0); self.assertEqual(used, 1)    # hom-ref, observed

        g = sqlite3.connect(":memory:"); g.row_factory = sqlite3.Row
        g.executescript("CREATE TABLE callable_regions(chrom TEXT,start INTEGER,end "
                        "INTEGER,status TEXT,mean_dp REAL,PRIMARY KEY(chrom,start));")
        g.execute("INSERT INTO callable_regions VALUES('1',700,800,'no_coverage',0.0)")
        raw, used, _, _, _ = _score_models(model, by_pos, "beta",_build_callable_lookup(g))
        self.assertAlmostEqual(raw, 0.1)   # no-coverage -> mean-imputed, not hom-ref
        self.assertEqual(used, 0)          # not counted as observed

        g.execute("UPDATE callable_regions SET status='callable', mean_dp=40")
        raw, used, _, _, _ = _score_models(model, by_pos, "beta",_build_callable_lookup(g))
        self.assertAlmostEqual(raw, 2.0); self.assertEqual(used, 1)    # callable -> hom-ref

    def test_homref_sensitive_caveat_on_coverageless_genome(self):
        """Complementary mitigation: a reference-allele-dominated score (effect==ref at
        every in-panel site -> ref_frac 1.0) that hits an extreme percentile on a genome
        with NO callable_regions track is flagged 'homref_sensitive' — the extreme may be
        a hom-ref-assumption artifact, not real signal."""
        with tempfile.TemporaryDirectory() as tmp:
            prs = os.path.join(tmp, "prs.db")
            c = sqlite3.connect(prs); build_prs_models.create_schema(c)
            c.execute("INSERT INTO prs_scores VALUES "
                      "('PGS_RR','Ref-dominated','EFO_R','beta',2,'GRCh37',NULL)")
            # sites the genome does NOT call (not in _build_genome) -> hom-ref assumed;
            # effect==ref=A so hom-ref dosage is 2 (the max) -> raw 4.0, panel all 0 -> pct 100
            c.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)", [
                ("PGS_RR", "1", 500, "A", "G", 1.0, 0.5, "A"),
                ("PGS_RR", "1", 600, "A", "G", 1.0, 0.5, "A")])
            c.execute("INSERT INTO prs_distributions VALUES('PGS_RR','EUR',?,'1000G',10)",
                      (json.dumps([0] * 10),))
            c.commit(); c.close()
            genome = os.path.join(tmp, "genome.db"); _build_genome(genome)  # no callable track
            _precompute(genome, prs)
            prev_g, prev_p = os.environ.get("GENOME_DB"), os.environ.get("PRS_DB")
            os.environ["GENOME_DB"], os.environ["PRS_DB"] = genome, prs
            try:
                f = run(polygenic_scores(score_id="PGS_RR", min_coverage=0.0,
                                         population="EUR")).factors[0]
                self.assertEqual(f.percentile, 100.0)
                self.assertIn("homref_sensitive", f.caveats)
            finally:
                for k, v in (("GENOME_DB", prev_g), ("PRS_DB", prev_p)):
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v

    def test_query_without_precompute_is_structured_error(self):
        """Raw scores live in prs_precomputed (per-genome). If a query matches scores but
        the genome has no fresh precompute for the served catalog, the tool must say so
        (actionable) — not silently return empty, and not fall back to the live scan that
        used to hang. Distinguishes 'precompute stale/missing' from 'no scores match'."""
        with tempfile.TemporaryDirectory() as tmp:
            d, cats = self._scores_dir(tmp)
            db = os.path.join(tmp, "prs.db")
            build_prs_models.main(["--scores-dir", d, "--categories", cats, "-o", db])
            genome = os.path.join(tmp, "genome.db"); _build_genome(genome)  # NO precompute
            prev_g, prev_p = os.environ.get("GENOME_DB"), os.environ.get("PRS_DB")
            os.environ["GENOME_DB"], os.environ["PRS_DB"] = genome, db
            try:
                e = run(polygenic_scores(score_id="PGS_TEST", min_coverage=0.0))
                self.assertIsInstance(e, ErrorOut)
                self.assertIn("precompute", (e.suggestion or "").lower())
            finally:
                for k, v in (("GENOME_DB", prev_g), ("PRS_DB", prev_p)):
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools required for region reads")
    def test_parallel_build_matches_single_threaded(self):
        """The multi-worker build must produce the same distributions as the single
        stream. With this fixture (--jobs 2) the dense chromosome splits into multiple
        single-position regions, exercising cross-worker partial-sum accumulation,
        per-region bcftools reads, and the not-in-panel impute path (the 1:999 site)."""
        with tempfile.TemporaryDirectory() as tmp:
            d, cats = self._scores_dir(tmp)
            plain = os.path.join(tmp, "panel.vcf")
            with open(plain, "w") as fh:
                fh.write(_VCF)
            vcf = os.path.join(tmp, "panel.vcf.gz")
            subprocess.run(["bcftools", "view", "-Oz", "-o", vcf, plain], check=True)
            subprocess.run(["bcftools", "index", "-t", vcf], check=True)
            samples = os.path.join(tmp, "s.panel")
            with open(samples, "w") as fh:
                fh.write(_SAMPLES)

            def run_build(jobs):
                db = os.path.join(tmp, f"prs{jobs}.db")
                build_prs_models.main(["--scores-dir", d, "--categories", cats, "-o", db])
                build_prs_distributions.main(["--prs-db", db, "--panel", vcf,
                                              "--samples", samples, "--jobs", str(jobs)])
                c = sqlite3.connect(db)
                out = {(r[0], r[1]): json.loads(r[2]) for r in c.execute(
                    "SELECT score_id,reference_population,stats_json FROM prs_distributions")}
                refs = dict(c.execute("SELECT pos, ref_allele FROM prs_models "
                                      "WHERE score_id='PGS_TEST'"))
                c.close()
                return out, refs

            single, single_refs = run_build(1)
            par, par_refs = run_build(2)
            self.assertEqual(set(single), set(par))
            self.assertTrue(single)                       # non-empty
            for k in single:
                self.assertEqual(len(single[k]), len(par[k]))
                for a, b in zip(single[k], par[k]):
                    self.assertAlmostEqual(a, b, places=6)
            self.assertEqual(single_refs, par_refs)       # ref_allele populated the same


if __name__ == "__main__":
    unittest.main()
