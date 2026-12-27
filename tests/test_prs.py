"""Hermetic tests for polygenic_scores + genome://prs/topics ([[prs-scoring]]).

Fixtures build prs.db from the SAME `build_prs_models.SCHEMA` the production builder
uses (no hand-rolled DDL — shape parity is asserted in test_schema_parity), point the
server at it via PRS_DB/GENOME_DB, and exercise the tool, the resource, and both build
scripts end to end. Stdlib only (unittest).
"""

from __future__ import annotations

import asyncio
import fcntl
import gzip
import io
import json
import math
import os
import select
import shutil
import signal
import sqlite3
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from contextlib import closing, nullcontext, redirect_stderr
from pathlib import Path
from unittest import mock

import numpy as np

from tests.prs_oracle import observed_panel
import build_prs_distributions
import build_prs_models
import build_prs_precomputed
from tests.interface_contract import next_args
from mcp_server import ancestry, config, prs_refresh, prs_store, scoring
from mcp_server.coverage import build_coverage_lookup
from mcp_server.resources import prs_topics_resource
from mcp_server.schemas import ErrorOut, PrsOut
from mcp_server.tools import polygenic_scores
from tests import stamp_coverage
from webapp import DDL


def run(coro):
    return asyncio.run(coro)


def _precompute(genome, prs):
    """Seed the genome DB's prs_precomputed table — the tool reads raw scores from there,
    so every fixture that queries must run this after building the genome + prs.db."""
    build_prs_precomputed.main(["--genome", genome, "--prs", prs])


def _build_genome(path):
    c = sqlite3.connect(path)
    c.executescript(DDL)
    c.execute("INSERT INTO meta VALUES ('build', 'GRCh37'), ('total_variants', '4')")
    c.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,filter,gt) "
                  "VALUES (?,?,?,?,?,?,?)", [
        ("1", 100, "rs1", "A", "G", "PASS", "1/1"),   # G/G
        ("1", 200, "rs2", "C", "T", "PASS", "0/1"),   # C/T
        ("1", 300, "rs3", "A", "T", "PASS", "0/0"),   # A/A (palindromic)
        ("2", 100, "rs4", "C", "G", "PASS", "1/1"),   # G/G
    ])
    c.commit(); c.close()


def _nominal_panel(encoded):
    panel = json.loads(encoded)
    return panel["lattice"] if isinstance(panel, dict) else panel


def _stamp_current(c):
    """Mark a fixture prs.db's distributions as built by the current scoring code
    (what build_prs_distributions --fill-eaf writes); unstamped ones are withheld."""
    c.execute("INSERT OR REPLACE INTO prs_meta VALUES ('distributions_version', ?)",
              (str(scoring.SCORING_VERSION),))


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
    # One supported and one unsupported score with current panels.
    c.execute("INSERT INTO prs_distributions VALUES (?,?,?,?,?)",
              ("PGS_BETA", "EUR", observed_panel([0, 1, 2, 3, 4, 5, 6, 7, 8, 9]), "1000G", 10))
    c.execute("INSERT INTO prs_distributions VALUES (?,?,?,?,?)",
              ("PGS_FLIP", "EUR", observed_panel([0, 1, 2, 3]), "1000G", 4))
    _stamp_current(c)
    c.commit(); c.close()


class PrsToolTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = cls.enterClassContext(tempfile.TemporaryDirectory())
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
        self.assertEqual((f.evidence.observed, f.evidence.imputed), (2, 1))
        self.assertIsNone(f.percentile)
        self.assertIsNone(f.reference_population)
        self.assertEqual(f.rank_withheld_reason, "insufficient_support")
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
        # min_coverage is passed explicitly: it defaults to 0.0 since 2026-12-13 (owner
        # decision: every quality level is included unless the caller asks otherwise).
        # PGS_BETA coverage 0.667 -> dropped entirely at 0.9.
        out = run(polygenic_scores(score_id="PGS_BETA", min_coverage=0.9))
        self.assertEqual(out.total_matches, 0)

    def test_the_default_coverage_keeps_a_low_coverage_score(self):
        """The same score the 0.9 bar drops is returned on the default call, with its real
        coverage, so the caller judges it instead of never seeing it. This is the test that
        fails if the default bar creeps back up."""
        out = run(polygenic_scores(score_id="PGS_BETA"))
        self.assertEqual(out.total_matches, 1)
        self.assertEqual([f.score_id for f in out.factors], ["PGS_BETA"])
        self.assertAlmostEqual(out.factors[0].coverage, 0.667, places=2)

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
        self.assertEqual(out.factors[0].score_id, "PGS_FLIP")
        self.assertEqual(out.factors[0].percentile, 62.5)
        self.assertTrue(all(f.percentile is None for f in out.factors[1:]))
        # Missing ranks sort by descending coverage then score ID.
        self.assertEqual([f.score_id for f in out.factors[1:]],
                         ["PGS_OR", "PGS_PAL", "PGS_BETA"])

    def test_population_fallback_is_only_reported_for_a_supported_rank(self):
        out = run(polygenic_scores(population="AFR"))
        factors = {f.score_id: f for f in out.factors}
        # Both have EUR distributions. The fallback must not override support.
        eligible, partial = factors["PGS_FLIP"], factors["PGS_BETA"]
        self.assertEqual((eligible.reference_population, eligible.percentile,
                          eligible.ancestry_flag), ("EUR", 62.5, "reference_population_mismatch"))
        self.assertEqual((partial.reference_population, partial.percentile,
                          partial.ancestry_flag), (None, None, None))
        self.assertEqual(partial.rank_withheld_reason, "insufficient_support")
        self.assertEqual(partial.caveats, ["unsupported_rank", "low_coverage"])

    def test_pagination_is_stable(self):
        a = run(polygenic_scores(min_coverage=0.0, population="EUR", limit=2, offset=0))
        b = run(polygenic_scores(**next_args(a)))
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

    def test_weights_that_are_not_additive_are_left_out_and_counted_as_missing(self):
        """A dominant weight counts once for one or two copies, a recessive one only for
        two. The sum added both per copy. No column stores the model of a row, so such a
        row cannot be scored. The published total must still contain it."""
        flags = "is_dominant\tis_recessive\tis_interaction"
        head, _, _ = _SCOREFILE.partition("rsID")
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "PGS_TEST.txt")
            with open(path, "w") as fh:
                fh.write(head.replace("variants_number=3", "variants_number=6")
                         + f"hm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\t{flags}\n"
                         + "1\t100\tG\tA\t1\tFalse\tFALSE\t\n1\t200\tG\tA\t1\tTrue\tFalse\tFalse\n"
                           "1\t300\tG\tA\t1\tFalse\tTRUE\tFalse\n1\t400\tG\tA\t1\tFalse\tFalse\tTrue\n"
                           "1\t500\tG\tA\t1\t\t\t\n1\t600\tG\tA\t1\ttrue\t\t\n")
            errors = io.StringIO()
            with redirect_stderr(errors):
                meta, rows = build_prs_models.parse_scorefile(path)
        self.assertEqual([row["pos"] for row in rows], [100, 500])
        self.assertEqual(meta["variants_number"], "6")
        self.assertIn("dropped 4/6 rows", errors.getvalue())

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
                # A plain build imputes NULL frequencies at 0 (the genome side uses the
                # panel's): not stamped current -> percentile withheld, with the reason.
                f = run(polygenic_scores(score_id="PGS_TEST", min_coverage=0.0,
                                         population="EUR")).factors[0]
                self.assertIsNone(f.percentile)
                self.assertIn("reference_distribution_outdated", f.caveats)

                build_prs_distributions.build(db, vcf, samples, "1000G", 1, True,
                                              fill_eaf=True)
                _precompute(genome, db)                # prs.db changed -> new signature
                out = run(polygenic_scores(score_id="PGS_TEST", min_coverage=0.0,
                                           population="EUR"))
                f = out.factors[0]
                self.assertAlmostEqual(f.raw_score, 2.9, places=6)
                self.assertEqual(f.rank_withheld_reason, "insufficient_support")
                self.assertIsNone(f.percentile)
                self.assertNotIn("reference_distribution_outdated", f.caveats)
                with sqlite3.connect(genome) as db_genome:
                    db_genome.execute("INSERT INTO variants(chrom,pos,ref,alt,gt,filter) "
                                      "VALUES ('1',999,'G','A','0/0','PASS')")
                    db_genome.execute("UPDATE meta SET value='5' WHERE key='total_variants'")
                db_genome.close()
                _precompute(genome, db)
                f = run(polygenic_scores(score_id="PGS_TEST", population="EUR")).factors[0]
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
                self.assertEqual(f.evidence.assumed, 1)
                self.assertEqual((f.variants_used, f.coverage), (0, 0))
                self.assertEqual(f.rank_withheld_reason, "no_support")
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
        model = [{"chrom": "1", "pos": 777, "effect_allele": "A", "other_allele": "G",
                  "weight": 1.0, "effect_allele_freq": 0.05, "ref_allele": "A"}]
        by_pos = {}  # genome has no call at 1:777

        raw, used = _raw_and_used(model, by_pos, "beta",None)   # no track
        self.assertAlmostEqual(raw, 2.0); self.assertEqual(used, 0)    # assumed

        g = sqlite3.connect(":memory:"); g.row_factory = sqlite3.Row
        g.executescript("CREATE TABLE callable_regions(chrom TEXT,start INTEGER,end "
                        "INTEGER,status TEXT,mean_dp REAL,PRIMARY KEY(chrom,start));")
        g.execute("INSERT INTO callable_regions VALUES('1',700,800,'no_coverage',0.0)")
        stamp_coverage(g)
        raw, used = _raw_and_used(model, by_pos, "beta", build_coverage_lookup(g))
        self.assertAlmostEqual(raw, 0.1)   # no-coverage -> mean-imputed, not hom-ref
        self.assertEqual(used, 0)          # not counted as observed

        g.execute("UPDATE callable_regions SET status='callable', mean_dp=40")
        raw, used = _raw_and_used(model, by_pos, "beta", build_coverage_lookup(g))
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
                      "('PGS_RR','Ref-dominated','EFO_R','beta',10,'GRCh37',NULL)")
            # Nine observed G/G sites contribute zero. A single assumed A/A
            # site drives the 100th percentile at exactly 90% support.
            c.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)", [
                ("PGS_RR", "1", pos, "A", "G", 1.0, 0.5, "A") for pos in range(500, 510)])
            c.execute("INSERT INTO prs_distributions VALUES('PGS_RR','EUR',?,'1000G',10)",
                      (observed_panel([0] * 10),))
            _stamp_current(c)
            c.commit(); c.close()
            genome = os.path.join(tmp, "genome.db"); _build_genome(genome)  # no callable track
            with sqlite3.connect(genome) as db:
                db.executemany("INSERT INTO variants(chrom,pos,ref,alt,gt,filter) "
                               "VALUES ('1',?,'A','G','1/1','PASS')", [(p,) for p in range(500, 509)])
                db.execute("UPDATE meta SET value='13' WHERE key='total_variants'")
            db.close()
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

    def test_platform_sensitive_caveat_marks_ref_dominated_extremes(self):
        """A score whose effect allele is the ref allele almost everywhere is effectively
        an ALT-allele count, which systematic platform-vs-low-coverage-panel calling
        differences push to the extremes (seen on a real 30x WGS). Such an extreme must be
        flagged 'platform_sensitive' EVEN WITH a coverage track (the homref_sensitive
        caveat doesn't fire then), while its percentile is left exactly as computed. A
        mid-range ref-dominated score and an extreme non-ref-dominated score are not
        flagged — the caveat marks uncertainty, it must not blanket-tag a score class."""
        with tempfile.TemporaryDirectory() as tmp:
            prs = os.path.join(tmp, "prs.db")
            c = sqlite3.connect(prs); build_prs_models.create_schema(c)
            rows = []
            for sid, ea, oa in (("PGS_RD", "A", "G"), ("PGS_RM", "A", "G"),
                                ("PGS_AX", "G", "A")):
                c.execute("INSERT INTO prs_scores VALUES (?,?,?,'beta',2,'GRCh37',NULL)",
                          (sid, sid, "EFO_" + sid))
                rows += [(sid, "1", 500, ea, oa, 1.0, 0.5, "A"),
                         (sid, "1", 600, ea, oa, 1.0, 0.5, "A")]
            c.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)", rows)
            # uncalled callable sites -> hom-ref A/A: RD/RM raw 4.0, AX raw 0.0
            for sid, lat in (("PGS_RD", [0] * 10),          # 4.0 above all -> pct 100
                             ("PGS_RM", list(range(10))),   # 4 below + half of 1 tie -> pct 45
                             ("PGS_AX", [1] * 10)):         # 0.0 below all -> pct 0
                c.execute("INSERT INTO prs_distributions VALUES(?,'EUR',?,'1000G',10)",
                          (sid, observed_panel(lat)))
            _stamp_current(c)
            c.commit(); c.close()
            genome = os.path.join(tmp, "genome.db"); _build_genome(genome)
            g = sqlite3.connect(genome)
            g.executescript("CREATE TABLE callable_regions(chrom TEXT,start INTEGER,end "
                            "INTEGER,status TEXT,mean_dp REAL,PRIMARY KEY(chrom,start));"
                            "INSERT INTO callable_regions VALUES('1',400,700,'callable',30);")
            stamp_coverage(g)
            g.commit(); g.close()
            _precompute(genome, prs)
            prev_g, prev_p = os.environ.get("GENOME_DB"), os.environ.get("PRS_DB")
            os.environ["GENOME_DB"], os.environ["PRS_DB"] = genome, prs
            try:
                f = {x.score_id: x for x in run(polygenic_scores(
                    trait="PGS_", min_coverage=0.0, population="EUR")).factors}
                self.assertEqual(f["PGS_RD"].percentile, 100.0)   # left as it is
                self.assertIn("platform_sensitive", f["PGS_RD"].caveats)
                self.assertNotIn("homref_sensitive", f["PGS_RD"].caveats)  # track present
                self.assertEqual(f["PGS_RM"].percentile, 45.0)
                self.assertNotIn("platform_sensitive", f["PGS_RM"].caveats)
                self.assertEqual(f["PGS_AX"].percentile, 0.0)
                self.assertNotIn("platform_sensitive", f["PGS_AX"].caveats)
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
                # ...and it starts the background re-precompute (self-healing after a
                # deploy / prs.db swap) and says so.
                with mock.patch("mcp_server.prs_refresh.refresh_prs_precompute",
                                return_value=True) as refresh:
                    e = run(polygenic_scores(score_id="PGS_TEST", min_coverage=0.0))
                refresh.assert_called_once()
                self.assertIsInstance(e, ErrorOut)
                self.assertEqual(e.entity, "prs_precomputed")
                self.assertEqual(e.suggestion, "a background precompute for this genome was "
                                 "started or is already running — retry later")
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
                out = {(r[0], r[1]): _nominal_panel(r[2]) for r in c.execute(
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


def _raw_and_used(*args):
    score = scoring.score_evidence(*args)
    return score.raw, score.counts.used


def _rec(ref, alt, gt):
    """One genome call as scoring.score_evidence reads it from by_pos."""
    return scoring.GenomeCall(ref, alt, gt)


def _model(pos, ea, oa, ref, freq=0.3, w=1.0):
    return {"chrom": "1", "pos": pos, "effect_allele": ea, "other_allele": oa,
            "weight": w, "effect_allele_freq": freq, "ref_allele": ref}


_EAF_VCF = ("##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n"
            "1\t100\t.\tA\tG\t.\t.\t.\tGT\t1|1\t0|1\t0|0\t1|1\n"
            "1\t300\t.\tC\tT\t.\t.\t.\tGT\t0|1\t.|.\t1|1\t0|0\n")


def _eaf_panel(tmp):
    vcf_path, samples = os.path.join(tmp, "panel.vcf"), os.path.join(tmp, "s.panel")
    with open(vcf_path, "w") as fh:
        fh.write(_EAF_VCF)
    with open(samples, "w") as fh:
        fh.write(_SAMPLES)
    return vcf_path, samples


def _eaf_db(db):
    c = sqlite3.connect(db); build_prs_models.create_schema(c)
    c.executemany("INSERT INTO prs_scores VALUES (?,?,?,?,?,?,?)", [
        ("PGS_E", "E", "EFO_E", "beta", 1, "GRCh37", None),
        ("PGS_E2", "E2", "EFO_E2", "beta", 1, "GRCh37", None),
        ("PGS_K", "K", "EFO_K", "beta", 2, "GRCh37", None)])
    c.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)", [
        # 1:300 T dosages S1..S4 = 1, missing, 2, 0 -> panel EAF 3/6 = 0.5
        ("PGS_E", "1", 300, "T", None, 1.0, None, None),
        ("PGS_E2", "1", 300, "T", None, 2.0, None, None),  # shares the site
        ("PGS_K", "1", 100, "G", "A", 1.0, 0.2, None),      # catalog freq kept
        ("PGS_K", "1", 999, "A", "G", 1.0, None, None)])    # not in panel
    c.commit(); c.close()
    return db


def _eaf_state(db):
    """({(score,pos): panel_eaf}, {(score,pop): lattice}); panel_eaf None when the column
    doesn't exist yet (no --fill-eaf run)."""
    c = sqlite3.connect(db)
    has = "panel_eaf" in {r[1] for r in c.execute("PRAGMA table_info(prs_models)")}
    f = {(r[0], r[1]): r[2] for r in c.execute(
        "SELECT score_id,pos," + ("panel_eaf" if has else "NULL") + " FROM prs_models")}
    d = {(r[0], r[1]): _nominal_panel(r[2]) for r in c.execute(
        "SELECT score_id,reference_population,stats_json FROM prs_distributions")}
    c.close()
    return f, d


class PrsAlleleMatchingTests(unittest.TestCase):
    """PGS Catalog rows whose other_allele is a multi-allelic set ('C/A') or missing used
    to match nothing, and scoring.score_evidence then scored the genome hom-ref at a site it HAD
    called — Factor V Leiden (1:169519049, effect T / other 'C/A' / ref T, genome C/C)
    got dosage 2 instead of 0 while the panel imputed 0, pinning the score at the 100th
    percentile. These tests pin the matching rules and the genome/panel parity."""

    def test_multiallelic_other_same_strand(self):
        # The Factor V row: the genome's C/C must count 0 copies of T, not be unmatched.
        self.assertEqual(scoring.effect_dosage(["C", "C"], "T", "C/A")[0], 0)
        self.assertEqual(scoring.effect_dosage(["T", "C"], "T", "C/A")[0], 1)
        self.assertEqual(scoring.effect_dosage(["T", "T"], "T", "C,A")[0], 2)  # ',' form too
        # T vs A in the set -> strand can't be resolved by complement: flagged, and a
        # T/T call is scored on the reported strand (never flipped to A/A = dosage 0).
        self.assertEqual(scoring.effect_dosage(["T", "T"], "T", "C/A"), (2, True))
        # An allele outside {effect} ∪ others (and not a clean flip) is unmatchable.
        self.assertIsNone(scoring.effect_dosage(["G", "T"], "T", "C/A")[0])

    def test_multiallelic_other_opposite_strand(self):
        # effect G, others {A,T}: complement(G)=C is not in the set -> not palindromic.
        # A C/T call can only be the model's G/A on the other strand -> 1 copy of G.
        self.assertEqual(scoring.effect_dosage(["C", "T"], "G", "A/T"), (1, False))
        self.assertEqual(scoring.effect_dosage(["C", "C"], "G", "A/T"), (2, False))
        # Palindromic set: no opposite-strand guess (T/T vs effect A, others {T,G} is
        # same-strand 0; but G/... flipped calls are refused rather than guessed).
        self.assertIsNone(scoring.effect_dosage(["C", "C"], "A", "T/G")[0])

    def test_missing_other_never_guesses_across_strands(self):
        for other in (None, ""):
            self.assertEqual(scoring.effect_dosage(["T", "C"], "T", other), (1, False))  # present
            self.assertEqual(scoring.effect_dosage(["T", "T"], "T", other), (2, False))
            # neither T nor its complement A: zero copies on either strand
            self.assertEqual(scoring.effect_dosage(["C", "G"], "T", other), (0, False))
            # A could be T on the opposite strand -> ambiguous, caller imputes
            self.assertEqual(scoring.effect_dosage(["A", "A"], "T", other), (None, False))
            self.assertEqual(scoring.effect_dosage(["A", "G"], "T", other), (None, False))
            # an indel record at a SNP site says nothing about the SNP
            self.assertEqual(scoring.effect_dosage(["TA", "T"], "T", other), (None, False))
        # other == effect ('A'/'A', PGS000348) carries no information -> the missing rule:
        # a C/C genome has no A on either strand -> 0 (it used to be unmatched -> hom-ref 2)
        for other in ("A", "A/A", "A/C"):
            self.assertEqual(scoring.effect_dosage(["C", "C"], "A", other)[0], 0)
        self.assertIsNone(scoring.effect_dosage(["T", "T"], "A", "A")[0])   # maybe A flipped

    def test_indel_model_never_matches_snv_record_and_vice_versa(self):
        """PGS000164 1:236104542: effect G / other GC (an insertion) counted the G of a
        genome C>G SNV call (dosage 2) while the panel imputed. The record's own REF/ALT
        decide its kind; a kind mismatch is no match (both sides then impute)."""
        self.assertIsNone(scoring.effect_dosage(["G", "G"], "G", "GC", ("C", "G"))[0])
        self.assertEqual(scoring.effect_dosage(["G", "GC"], "G", "GC", ("G", "GC"))[0], 1)
        self.assertEqual(scoring.effect_dosage(["GC", "GC"], "G", "GC", ("G", "GC"))[0], 0)
        # SNV model at an indel record: the anchor base G is not the SNP's G
        self.assertIsNone(scoring.effect_dosage(["G", "G"], "G", "C", ("G", "GC"))[0])
        self.assertIsNone(scoring.effect_dosage(["G", "G"], "G", None, ("G", "GC"))[0])
        # a SNV record still matches a SNV model (multi-allelic SNV record too)
        self.assertEqual(scoring.effect_dosage(["G", "G"], "G", "C", ("C", "G"))[0], 2)
        self.assertEqual(scoring.effect_dosage(["C", "T"], "T", "C", ("C", "G,T"))[0], 1)

    def test_single_other_unchanged(self):
        """Regression guard: the ordinary single-allele cases keep their old answers."""
        self.assertEqual(scoring.effect_dosage(["A", "G"], "G", "A"), (1, False))
        self.assertEqual(scoring.effect_dosage(["C", "A"], "G", "A"), (None, False))  # mixed
        self.assertEqual(scoring.effect_dosage(["C", "C"], "G", "T"), (2, False))    # flip
        self.assertEqual(scoring.effect_dosage(["A", "A"], "A", "T"), (2, True))     # palindrome
        self.assertEqual(scoring.effect_dosage(["T", "T"], "A", "T"), (0, True))

    def test_called_but_unmatchable_site_is_imputed_not_homref(self):
        # Factor V: effect T == ref T; genome REF T ALT C GT 1/1 (C/C). Now matched -> 0.
        fv = [_model(169519049, "T", "C/A", "T", freq=None)]
        by_pos = {("1", 169519049): [_rec("T", "C", "1/1")]}
        raw, used = _raw_and_used(fv, by_pos, "beta")
        self.assertEqual((raw, used), (0.0, 1))        # was 2.0 (hom-ref T/T)
        # A call the model can't interpret (G/G at an effect-T/other-C site) must NOT
        # fall back to hom-ref (dosage 2 here): the genome called something -> impute.
        m = [_model(500, "T", "C", "T", freq=0.3)]
        for rec in (_rec("T", "G", "0/1"),       # T/G: neither strand of T/C
                    _rec("T", "G", "./."),       # no-call record
                    _rec("TA", "T", "0/1")):     # indel record at the SNP position
            raw, used = _raw_and_used(m, {("1", 500): [rec]}, "beta")
            self.assertAlmostEqual(raw, 0.6, msg=rec)   # 2*0.3, not hom-ref 2.0
            self.assertEqual(used, 0, msg=rec)
        # With no record, keep the assumed dosage outside supported coverage.
        raw, used = _raw_and_used(m, {}, "beta")
        self.assertEqual((raw, used), (2.0, 0))
        # PGS000348-like: other == effect == ref A, genome C/C -> 0, not hom-ref 2.
        raw, used = _raw_and_used([_model(128485038, "A", "A", "A")],
                                           {("1", 128485038): [_rec("A", "C", "1/1")]},
                                           "beta")
        self.assertEqual((raw, used), (0.0, 1))
        # PGS000164-like: insertion model at a genome SNV call C>G 1/1 -> imputed, not 2.
        raw, used = _raw_and_used([_model(236104542, "G", "GC", "C")],
                                           {("1", 236104542): [_rec("C", "G", "1/1")]},
                                           "beta")
        self.assertAlmostEqual(raw, 0.6); self.assertEqual(used, 0)

    def test_panel_vector_path_matches_genome_scalar_path(self):
        """Every panel sample scored by the vectorised builder must get exactly the raw
        score scoring.score_evidence gives a genome with that sample's calls — including the
        multi-allelic / missing other_allele rows and missing genotypes (both sides
        impute). If the genome side asserted hom-ref at a called site, or the panel's
        fast path keyed on a literal {effect, other} pair, these would diverge."""
        vcf = [  # (pos, REF, ALT, gts for 5 samples)
            (500, "T", "C", ["1|1", "0|1", "0|0", ".|.", "1|1"]),    # Factor V-like
            (600, "A", "G", ["0|1", "1|1", "0|0", "0|1", ".|."]),    # NULL other
            (700, "A", "G", ["0|0", "0|1", "1|1", "1|1", "0|0"]),    # NULL other, T: ambig
            (800, "C", "T", ["0|1", "1|1", "0|0", "0|0", "1|0"]),    # multi other, flip
            (900, "A", "G", ["0|1", "0|0", "1|1", "0|1", "0|1"]),    # plain biallelic
            (1000, "A", "G,C", ["0|2", "2|2", "1|2", "0|0", ".|."]),  # multi-allelic site
            (1100, "C", "G", ["1|1", "0|1", "0|0", "1|1", "0|1"]),   # SNV vs indel model
            (1200, "G", "GC", ["0|0", "0|1", "1|1", "0|0", "0|1"]),  # indel vs SNV model
            (1300, "G", "GC", ["0|0", "0|1", "1|1", "0|0", "0|1"]),  # indel vs indel model
            (1400, "A", "C", ["1|1", "0|1", "0|0", "1|1", "0|0"]),   # other == effect
        ]
        models = [
            _model(500, "T", "C/A", "T", w=1.0),
            _model(600, "G", None, "A", w=0.5),
            _model(700, "T", None, "A", w=0.7),
            _model(800, "G", "A/T", "C", w=1.3),
            _model(900, "G", "A", "A", w=-0.4),
            _model(1000, "C", "A/G", "A", w=0.9),
            _model(1100, "G", "GC", "C", w=1.1),
            _model(1200, "G", "C", "G", w=0.6),
            _model(1300, "GC", "G", "G", w=0.8),
            _model(1400, "A", "A", "A", w=1.7),
        ]
        positions = {("1", p) for p, *_ in vcf}
        sites = {}
        for pos, ref, alt, gts in vcf:
            k, v = build_prs_distributions._parse_site(
                ["1", str(pos), ".", ref, alt, ".", ".", ".", "GT", *gts], positions)
            sites[k] = v
        raw = build_prs_distributions._accumulate(
            (("1", m["pos"], m["effect_allele"], m["other_allele"], m["weight"],
              m["effect_allele_freq"]) for m in models),
            "beta", np.zeros(5), sites)
        for i in range(5):
            by_pos = {("1", pos): [_rec(ref, alt, gts[i].replace("|", "/"))]
                      for pos, ref, alt, gts in vcf}
            self.assertAlmostEqual(raw[i], scoring.score_evidence(models, by_pos, "beta").raw,
                                   places=9, msg=f"sample {i}")
        # Factor V-like site alone: sample 0 is C/C -> 0 copies of T (was imputed 0.6
        # on the panel and hom-ref 2 on the genome before the fix).
        fv = build_prs_distributions._bi_eff("T", "C/A", "T", "C",
                                             sites[("1", 500)][3], 9.0)
        self.assertEqual(list(fv), [0.0, 1.0, 2.0, 9.0, 0.0])
        # insertion model at the SNV record: every sample imputed, never the SNV's G
        self.assertEqual(list(build_prs_distributions._bi_eff(
            "G", "GC", "C", "G", sites[("1", 1100)][3], 9.0)), [9.0] * 5)

    def test_fill_eaf_imputes_and_persists_panel_frequency(self):
        """effect_allele_freq is NULL for most catalog rows, so missing genotypes (panel)
        and no-coverage sites (genome) were both imputed at dosage 0. --fill-eaf imputes
        at the panel's effect-allele frequency and persists it (panel_eaf), so the genome
        side uses the SAME number; a catalog-supplied frequency is never overwritten."""
        with tempfile.TemporaryDirectory() as tmp:
            vcf_path, samples = _eaf_panel(tmp)
            make_db = lambda name: _eaf_db(os.path.join(tmp, name))  # noqa: E731
            state = _eaf_state
            off = make_db("off.db")
            build_prs_distributions.build(off, vcf_path, samples, "1000G", 1, True)
            f, d = state(off)
            self.assertIsNone(f[("PGS_E", 300)])            # flag off: nothing persisted
            self.assertEqual(d[("PGS_E", "EUR")], [0.0, 1.0])   # S2 missing -> 0

            on = make_db("on.db")
            c = build_prs_distributions.build(on, vcf_path, samples, "1000G", 1, True,
                                              fill_eaf=True)
            f, d = state(on)
            self.assertAlmostEqual(f[("PGS_E", 300)], 0.5)
            self.assertAlmostEqual(f[("PGS_E2", 300)], 0.5)  # every score at the site
            self.assertIsNone(f[("PGS_K", 100)])   # catalog freq present -> no panel value
            self.assertIsNone(f[("PGS_K", 999)])             # no panel data -> stays NULL
            con = sqlite3.connect(on)
            self.assertEqual(con.execute("SELECT effect_allele_freq FROM prs_models WHERE "
                                         "score_id='PGS_K' AND pos=100").fetchone()[0], 0.2)
            con.close()                                       # catalog value untouched
            self.assertEqual(d[("PGS_E", "EUR")], [1.0, 1.0])   # S2 imputed 2*0.5
            self.assertEqual(c["eaf_filled"], 1)

            # Genome side: rows read the way build_prs_precomputed reads them (catalog
            # freq, else panel_eaf) impute a no-coverage 1:300 at the same 2*0.5.
            con = sqlite3.connect(on); con.row_factory = sqlite3.Row
            rows = con.execute(f"SELECT chrom,pos,effect_allele,other_allele,weight,"
                               f"{prs_store.freq_expr(con)} AS effect_allele_freq,ref_allele "
                               "FROM prs_models WHERE score_id='PGS_E'").fetchall()
            con.close()
            self.assertAlmostEqual(
                scoring.score_evidence(rows, {}, "beta", lambda nc, pos: "no_coverage").raw, 1.0)

    def test_fill_eaf_rebuild_refreshes_panel_values_only(self):
        """Why panel_eaf is its own column: a later rebuild (new/changed panel) must
        replace panel-derived frequencies — including clearing one for a site no longer
        in the panel, which the genome side would otherwise keep imputing with — while
        catalog-supplied frequencies are never touched."""
        with tempfile.TemporaryDirectory() as tmp:
            vcf_path, samples = _eaf_panel(tmp)
            db = _eaf_db(os.path.join(tmp, "p.db"))
            build_prs_distributions.build(db, vcf_path, samples, "1000G", 1, True,
                                          fill_eaf=True)
            self.assertAlmostEqual(_eaf_state(db)[0][("PGS_E", 300)], 0.5)
            # new panel: 1:300 now all T/T -> 1.0; 1:100 gone from the panel
            with open(vcf_path, "w") as fh:
                fh.write(_EAF_VCF.split("1\t100\t")[0]
                         + "1\t300\t.\tC\tT\t.\t.\t.\tGT\t1|1\t1|1\t1|1\t1|1\n")
            c = sqlite3.connect(db)
            c.execute("UPDATE prs_models SET panel_eaf=0.7 WHERE score_id='PGS_K' AND pos=999")
            c.commit(); c.close()                      # simulate a stale panel value
            build_prs_distributions.build(db, vcf_path, samples, "1000G", 1, True,
                                          fill_eaf=True)
            f, _ = _eaf_state(db)
            self.assertAlmostEqual(f[("PGS_E", 300)], 1.0)   # refreshed, not kept
            self.assertIsNone(f[("PGS_K", 999)])             # stale value cleared
            c = sqlite3.connect(db)
            self.assertEqual(c.execute("SELECT effect_allele_freq FROM prs_models WHERE "
                                       "score_id='PGS_K' AND pos=100").fetchone()[0], 0.2)
            c.close()

    def test_only_a_fill_eaf_build_stamps_distributions_current(self):
        """Percentiles are served only from distributions stamped with the current
        scoring version: a plain build (imputing NULL frequencies at 0, unlike the genome
        side) must not stamp; a --fill-eaf build must; and a failed rebuild preserves the last
        complete distribution. A failed initial fill stays unversioned."""
        with tempfile.TemporaryDirectory() as tmp:
            vcf_path, samples = _eaf_panel(tmp)
            db = _eaf_db(os.path.join(tmp, "p.db"))
            build_prs_distributions.build(db, vcf_path, samples, "1000G", 1, True)
            c = sqlite3.connect(db)
            self.assertFalse(prs_store.distributions_current(c))
            c.close()
            build_prs_distributions.build(db, vcf_path, samples, "1000G", 1, True,
                                          fill_eaf=True)
            c = sqlite3.connect(db)
            self.assertTrue(prs_store.distributions_current(c))
            c.close()
            with mock.patch.object(build_prs_distributions, "_persist_eaf",
                                   side_effect=RuntimeError("disk full")):
                with self.assertRaises(RuntimeError):
                    build_prs_distributions.build(db, vcf_path, samples, "1000G", 1,
                                                  True, fill_eaf=True)
            c = sqlite3.connect(db)
            self.assertTrue(prs_store.distributions_current(c))
            c.close()
            scratch = _eaf_db(os.path.join(tmp, "scratch.db"))
            with mock.patch.object(build_prs_distributions, "_persist_eaf",
                                   side_effect=RuntimeError("disk full")):
                with self.assertRaises(RuntimeError):
                    build_prs_distributions.build(scratch, vcf_path, samples, "1000G", 1,
                                                  True, fill_eaf=True)
            with sqlite3.connect(scratch) as db:
                self.assertFalse(prs_store.distributions_current(db))

    def test_a_catalog_built_before_prs_meta_existed_is_not_current(self):
        """The fail-safe that actually fires on a rollout: every deployed prs.db predates
        the `prs_meta` table, so the gate must read a MISSING table as "not current", not
        raise. Untested until now, which left the one branch the first deploy takes to
        chance."""
        with tempfile.TemporaryDirectory() as tmp:
            db = os.path.join(tmp, "old.db")
            c = sqlite3.connect(db)
            build_prs_models.create_schema(c)
            c.execute("DROP TABLE prs_meta")         # the pre-prs_meta catalog shape
            c.commit()
            self.assertFalse(prs_store.distributions_current(c))
            c.close()

    @unittest.skipUnless(shutil.which("bcftools"), "bcftools required for region reads")
    def test_fill_eaf_parallel_matches_single_threaded(self):
        """The worker path (EAFs returned per region, streamed via a temp file, then
        persisted) must fill exactly what the single-threaded build does."""
        with tempfile.TemporaryDirectory() as tmp:
            plain, samples = _eaf_panel(tmp)
            vcf = plain + ".gz"
            subprocess.run(["bcftools", "view", "-Oz", "-o", vcf, plain], check=True)
            subprocess.run(["bcftools", "index", "-t", vcf], check=True)
            single = _eaf_db(os.path.join(tmp, "single.db"))
            build_prs_distributions.build(single, vcf, samples, "1000G", 1, True,
                                          fill_eaf=True)
            par = _eaf_db(os.path.join(tmp, "par.db"))
            c = build_prs_distributions.build_parallel(par, vcf, samples, "1000G", 1,
                                                       True, 2, fill_eaf=True)
            self.assertEqual(c["eaf_filled"], 1)
            self.assertEqual(_eaf_state(single), _eaf_state(par))
            self.assertAlmostEqual(_eaf_state(par)[0][("PGS_E2", 300)], 0.5)

    def test_fill_eaf_requires_population_and_force(self):
        """Without one population's panel the frequency isn't the agreed (EUR) one, and
        without --force kept distributions would disagree with the persisted values."""
        args = ["--prs-db", "x.db", "--panel", "p.vcf", "--samples", "s", "--fill-eaf"]
        self.assertEqual(build_prs_distributions.main(args + ["--force"]), 2)
        self.assertEqual(build_prs_distributions.main(args + ["--population", "EUR"]), 2)

    def test_precompute_from_older_scoring_code_is_stale(self):
        """Raw scores changed with the scoring code, but prs.db didn't: a precompute
        stamped with the bare catalog sig (pre-versioning) must not be served."""
        from mcp_server import config
        with tempfile.TemporaryDirectory() as tmp:
            prs = os.path.join(tmp, "prs.db"); _build_prs(prs)
            genome = os.path.join(tmp, "genome.db"); _build_genome(genome)
            _precompute(genome, prs)
            g = sqlite3.connect(genome)
            g.execute("UPDATE prs_precomputed SET catalog_sig=?", (config.catalog_sig(prs),))
            g.commit(); g.close()
            prev_g, prev_p = os.environ.get("GENOME_DB"), os.environ.get("PRS_DB")
            os.environ["GENOME_DB"], os.environ["PRS_DB"] = genome, prs
            try:
                with mock.patch("mcp_server.prs_refresh.refresh_prs_precompute",
                                return_value=False):
                    e = run(polygenic_scores(score_id="PGS_BETA", min_coverage=0.0))
                self.assertIsInstance(e, ErrorOut)
                self.assertEqual(e.entity, "prs_precomputed")
                self.assertEqual(e.suggestion, "no background precompute was started — retry "
                                 "the query and, if the error persists, run "
                                 "build_prs_precomputed.py for this genome against the "
                                 "served prs.db")
            finally:
                for k, v in (("GENOME_DB", prev_g), ("PRS_DB", prev_p)):
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v



class PrsAutoRefreshTests(unittest.TestCase):
    """After a deploy (scoring version bump) or a prs.db swap every stored precompute is
    stale; nobody should have to run build_prs_precomputed.py by hand. And on a
    scale-to-zero Fly machine background work must hold the machine awake, or the proxy
    stops it mid-job."""

    def _dbs(self, tmp):
        prs = os.path.join(tmp, "prs.db"); _build_prs(prs)
        genome = os.path.join(tmp, "genome.db"); _build_genome(genome)
        return genome, prs

    def _watch_workers(self):
        """Join actual workers even if a fast one unregisters before the call returns."""
        self.enterContext(mock.patch.dict(os.environ, {
            "GENOSCOPE_KEEPAWAKE_URL": "http://example.invalid/health",
            "GENOSCOPE_KEEPAWAKE_INTERVAL": "0.01",
        }))
        self.enterContext(mock.patch("urllib.request.urlopen"))
        start = threading.Thread.start
        self.workers, self.pingers = [], []
        self.fail_start = None

        def watch(thread):
            if thread.name == self.fail_start:
                self.fail_start = None
                raise RuntimeError("/private/subject?secret")
            start(thread)
            if thread.name == "prs-refresh":
                self.workers.append(thread)
            elif thread.name == "keep-awake":
                self.pingers.append(thread)

        self.enterContext(mock.patch.object(threading.Thread, "start", watch))

    def _wait(self, genome):
        for group in (self.workers, self.pingers):
            for thread in group:
                thread.join(timeout=30)
                self.assertFalse(thread.is_alive())
        self.assertNotIn(genome, prs_refresh._refreshing)
        self.assertEqual(prs_refresh._awake_n, 0)
        self.assertIsNone(prs_refresh._awake_thread)

    def test_managed_refresh_prefix_preserves_cli_and_descriptors(self):
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(subprocess, "run", return_value=subprocess.CompletedProcess([], 0)) as run:
            genome, prs = self._dbs(tmp)
            token = prs_refresh.command_prefix.set(("supervisor", "--"))
            try:
                prs_refresh._refresh(genome, prs, (17,))
            finally:
                prs_refresh.command_prefix.reset(token)
            self.assertEqual(prs_refresh.command_prefix.get(), ())
            self.assertEqual(run.call_args.args[0], [
                "supervisor", "--", prs_refresh.sys.executable,
                str(prs_refresh.SCRIPT_DIR / "build_prs_precomputed.py"),
                "--genome", genome, "--prs", prs, "--if-stale"])
            self.assertEqual(run.call_args.kwargs["pass_fds"], (17,))
            self.assertEqual(run.call_args.kwargs["env"]["GENOSCOPE_JOB_FD"], "17")

    def test_stale_genome_is_refreshed_in_background(self):
        self._watch_workers()
        with tempfile.TemporaryDirectory() as tmp:
            genome, prs = self._dbs(tmp)
            self.assertFalse(prs_store.precompute_fresh(genome, prs))   # never computed
            self.assertTrue(prs_refresh.refresh_prs_precompute(genome, prs))
            self._wait(genome)
            self.assertEqual((len(self.workers), len(self.pingers)), (1, 1))
            log = Path(tmp, "prs_refresh.log").read_text()
            self.assertIn("PRS refresh started", log)
            self.assertIn("PRS refresh succeeded", log)
            self.assertNotIn(tmp, log)
            self.assertNotIn("PGS_", log)
            self.assertTrue(prs_store.precompute_fresh(genome, prs))
            with self.assertLogs(prs_refresh.__name__, "INFO") as messages:
                self.assertFalse(prs_refresh.refresh_prs_precompute(genome, prs))
                self.assertFalse(prs_refresh.refresh_prs_precompute(genome, prs + ".missing"))
            self.assertIn("skipped (fresh)", messages.output[0])
            self.assertIn("skipped (missing input)", messages.output[1])
            # a scoring-code change makes it stale again
            with mock.patch.object(scoring, "SCORING_VERSION", 999):
                self.assertFalse(prs_store.precompute_fresh(genome, prs))

    def test_deduplicates_while_running_and_retries_after_failures(self):
        self._watch_workers()
        entered, release = threading.Event(), threading.Event()
        awake = []

        def blocked(*args, **kwargs):
            awake.append(prs_refresh._awake_n)
            entered.set()
            return subprocess.CompletedProcess(args, 1 if release.wait(10) else 99)

        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(subprocess, "run", side_effect=blocked) as child:
            genome, prs = self._dbs(tmp)
            try:
                self.assertTrue(prs_refresh.refresh_prs_precompute(genome, prs))
                self.assertTrue(entered.wait(10))
                self.assertTrue(prs_refresh.refresh_prs_precompute(genome, prs))
                self.assertEqual(len(self.workers), 1)
                self.assertEqual(awake, [1])
            finally:
                release.set()
                self._wait(genome)
            child.assert_called_once()
            self.assertEqual(child.call_args.kwargs["timeout"], 6 * 60 * 60)
            child.side_effect = [OSError("/private/subject?secret"),
                                 subprocess.CompletedProcess([], 2),
                                 subprocess.CompletedProcess([], 0)]
            for attempt in range(2, 5):
                self.assertTrue(prs_refresh.refresh_prs_precompute(genome, prs))
                self._wait(genome)
                self.assertEqual(child.call_count, attempt)
            log = Path(tmp, "prs_refresh.log").read_text()
            self.assertIn("failed (exit 1)", log)
            self.assertIn("failed (worker setup or execution)", log)
            self.assertIn("skipped (no catalog)", log)
            self.assertIn("succeeded", log)
            self.assertNotIn("secret", log)

    def test_thread_start_failures_release_state_and_allow_retry(self):
        self._watch_workers()
        for name in ("prs-refresh", "keep-awake"):
            with self.subTest(thread=name), tempfile.TemporaryDirectory() as tmp, \
                    mock.patch.object(subprocess, "run") as child:
                self.fail_start = name
                child.return_value.returncode = 0
                genome, prs = self._dbs(tmp)
                if name == "prs-refresh":
                    with self.assertLogs(prs_refresh.__name__, "ERROR") as messages:
                        self.assertFalse(prs_refresh.refresh_prs_precompute(genome, prs))
                    log = messages.output[0]
                else:
                    self.assertTrue(prs_refresh.refresh_prs_precompute(genome, prs))
                    self._wait(genome)
                    log = Path(tmp, "prs_refresh.log").read_text()
                self.assertIn("failed", log)
                self.assertNotIn("secret", log)
                self._wait(genome)
                child.assert_not_called()
                self.assertTrue(prs_refresh.refresh_prs_precompute(genome, prs))
                self._wait(genome)
                child.assert_called_once()

    def test_log_errors_are_sanitized_and_do_not_repeat_work(self):
        self._watch_workers()
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(subprocess, "run", return_value=mock.Mock(returncode=0)) as child:
            genome, prs = self._dbs(tmp)
            broken = mock.mock_open()
            broken().write.side_effect = OSError("/private/subject?secret")
            with mock.patch.object(prs_refresh, "open", create=True,
                                   side_effect=[PermissionError(genome), broken()]), \
                    self.assertLogs(prs_refresh.__name__, "ERROR") as messages:
                self.assertTrue(prs_refresh.refresh_prs_precompute(genome, prs))
                self._wait(genome)
            child.assert_called_once()
            self.assertEqual([m.getMessage() for m in messages.records], [
                "PRS refresh log unavailable. PRS refresh started",
                "PRS refresh log unavailable. PRS refresh succeeded",
            ])

    def test_finished_worker_does_not_remove_a_replacement(self):
        self._watch_workers()
        replacement = threading.Thread()
        with tempfile.TemporaryDirectory() as tmp, mock.patch.dict(prs_refresh._refreshing):
            genome, prs = self._dbs(tmp)

            def replace(*args, **kwargs):
                with prs_refresh._refresh_lock:
                    prs_refresh._refreshing[genome] = replacement
                return subprocess.CompletedProcess(args, 0)

            with mock.patch.object(subprocess, "run", side_effect=replace):
                self.assertTrue(prs_refresh.refresh_prs_precompute(genome, prs))
                self.workers[0].join(timeout=30)
                self.assertFalse(self.workers[0].is_alive())
                self.assertIs(prs_refresh._refreshing.pop(genome), replacement)
                self._wait(genome)

    def _stale_cache(self, *, pending=False):
        import webapp
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        uploads = root / "uploads"
        self.enterContext(mock.patch.object(config, "SCRIPT_DIR", root))
        self.enterContext(mock.patch.object(webapp, "UPLOADS", uploads))
        self.enterContext(mock.patch.dict(os.environ, {"PRS_DB": str(root / "prs.db")}))
        os.environ.pop("GENOME_DB", None)
        latest = uploads / "latest" / "result.sqlite"
        older = uploads / "older" / "result.sqlite"
        for path, stamp in ((older, "1"), (latest, "pending" if pending else "2")):
            path.parent.mkdir(parents=True)
            _build_genome(path)
            with closing(sqlite3.connect(path)) as db, db:
                db.execute("INSERT INTO meta VALUES ('published_ns', ?)", (stamp,))
        webapp.publication.activate(uploads, "older" if pending else "latest", adopt_legacy=True)
        genome, prs = str(latest), config.prs_db_path()
        _build_prs(prs)
        _precompute(genome, prs)
        with closing(sqlite3.connect(genome)) as db, db:
            sig = db.execute("SELECT catalog_sig FROM prs_precomputed").fetchone()[0]
            db.execute("UPDATE prs_precomputed SET catalog_sig='old'")
        return genome, sig

    @staticmethod
    def _signatures(genome):
        # Even a SELECT on a default connection could repair the journal for us.
        with closing(sqlite3.connect(Path(genome).as_uri() + "?mode=ro", uri=True)) as db:
            return db.execute("SELECT catalog_sig FROM prs_precomputed").fetchall()

    @staticmethod
    def _writer(genome, sig, mode, children=None):
        # Wait for the child to spill dirty pages before run() starts its timer.
        # The same barrier lets us simulate a crash with no surviving supervisor.
        popen = subprocess.Popen
        script = """
import fcntl, os, signal, sqlite3, sys, time
lock = open(sys.argv[1] + '.prs-precompute.lock', 'a')
fcntl.flock(lock, fcntl.LOCK_EX)
db = sqlite3.connect(sys.argv[1])
db.execute('PRAGMA cache_size=2')
db.execute('PRAGMA cache_spill=ON')
db.execute('UPDATE prs_precomputed SET catalog_sig=?', (sys.argv[2],))
db.execute("INSERT INTO meta VALUES('spill', zeroblob(262144))")
if sys.argv[3] == 'commit':
    db.commit()
print('ready', flush=True)
if sys.argv[3] == 'crash':
    os.kill(os.getpid(), signal.SIGKILL)
time.sleep(60)
"""
        def ready(*args, **kwargs):
            proc = popen([sys.executable, "-c", script, genome, sig, mode],
                         stdout=subprocess.PIPE)
            if (select.select([proc.stdout], [], [], 20)[0]
                    and proc.stdout.readline() == b"ready\n"):
                if children is not None:
                    children.append(proc)
                return proc
            proc.kill()
            proc.wait(timeout=10)
            proc.stdout.close()
            raise AssertionError("child did not reach transaction barrier")

        return ready

    def test_timeout_reaps_child_and_respects_commit_boundary(self):
        import webapp
        self._watch_workers()
        for mode in ("pending", "commit", "crash", "busy"):
            with self.subTest(mode=mode):
                genome, sig = self._stale_cache()
                children = []
                start = self._writer(genome, sig, mode, children)
                timeout = 10 if mode == "crash" else 0.1
                with mock.patch.object(subprocess, "Popen", side_effect=start), \
                        mock.patch.object(prs_refresh, "PRS_TIMEOUT", timeout), \
                        mock.patch.object(fcntl, "flock", wraps=fcntl.flock) as lock:
                    if mode == "busy":
                        lock.side_effect = BlockingIOError("/private/subject?secret")
                    self.assertTrue(prs_refresh.refresh_prs_precompute())
                    self._wait(genome)
                self.assertEqual(len(children), 1)
                self.assertEqual(children[0].returncode, -signal.SIGKILL)
                with self.assertRaises(ChildProcessError):
                    os.waitpid(children[0].pid, os.WNOHANG)
                log = Path(genome).with_name("prs_refresh.log").read_text()
                self.assertIn("failed (exit -9)" if mode == "crash" else "timed out", log)
                if mode == "busy":
                    lock.assert_called_once_with(mock.ANY, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    self.assertIn("journal recovery deferred", log)
                    self.assertNotIn("secret", log)
                    self.assertNotIn(genome, log)
                    self.assertIsNone(config.genome_db_path())
                    with self.assertRaises(webapp.HTTPException) as unavailable:
                        webapp.current()
                    self.assertEqual(unavailable.exception.status_code, 503)
                    continue
                self.assertEqual(config.genome_db_path(), genome)
                self.assertEqual(webapp.current()["active_job_id"], "latest")
                self.assertEqual(self._signatures(genome), [(sig if mode == "commit" else "old",)] * 4)
                with mock.patch.object(subprocess, "run") as retry:
                    retry.return_value.returncode = 0
                    self.assertEqual(prs_refresh.refresh_prs_precompute(), mode != "commit")
                    self._wait(genome)
                    self.assertEqual(retry.call_count, int(mode != "commit"))

    def test_startup_recovers_before_selection_without_catalog(self):
        import webapp

        async def restart():
            async with webapp.lifespan(webapp.app):
                pass

        genome, sig = self._stale_cache()
        Path(config.prs_db_path()).unlink()
        crash = self._writer(genome, sig, "crash")
        with crash() as child:
            self.assertEqual(child.wait(timeout=10), -signal.SIGKILL)
        with self.assertRaises(sqlite3.OperationalError) as error:
            self._signatures(genome)
        self.assertEqual(error.exception.sqlite_errorname, "SQLITE_READONLY_ROLLBACK")
        self.assertIsNone(config.genome_db_path())
        with self.assertRaises(webapp.HTTPException) as unavailable:
            webapp.current()
        self.assertEqual(unavailable.exception.status_code, 503)

        with mock.patch.object(webapp.genoscope_mcp.session_manager, "run", return_value=nullcontext()), \
                mock.patch.object(subprocess, "run") as build:
            # An explicit genome restricts recovery to that file.
            with mock.patch.dict(os.environ, {"GENOME_DB": genome + ".absent"}):
                run(restart())
            self.assertIsNone(config.genome_db_path())
            run(restart())
            self.assertEqual(config.genome_db_path(), genome)
            self.assertEqual(webapp.current()["active_job_id"], "latest")
            self.assertEqual(self._signatures(genome), [("old",)] * 4)
            with crash() as child:
                self.assertEqual(child.wait(timeout=10), -signal.SIGKILL)
            with mock.patch.dict(os.environ, {"GENOME_DB": genome}):
                run(restart())
                self.assertEqual(self._signatures(genome), [("old",)] * 4)
            build.assert_not_called()

    def test_upload_timeout_recovers_before_next_step(self):
        import webapp
        for busy in (False, True):
            with self.subTest(busy=busy):
                genome, sig = self._stale_cache(pending=True)
                directory = Path(genome).parent
                worker = webapp._Upload("latest", directory / "input.vcf", directory)
                start = self._writer(genome, sig, "pending")
                phase = webapp.Phase.PRS_PRECOMPUTE
                with mock.patch.object(webapp, "_enter_phase"), \
                        mock.patch.object(webapp, "_finish_phase") as finish, \
                        mock.patch.object(subprocess, "Popen", side_effect=start), \
                        mock.patch.object(prs_refresh, "PRS_TIMEOUT", 0.1), \
                        mock.patch.object(fcntl, "flock", wraps=fcntl.flock) as lock:
                    if busy:
                        lock.side_effect = BlockingIOError("/private/subject?secret")
                    self.assertEqual(worker.step(phase, "build_prs_precomputed.py",
                                                 "--genome", "result.sqlite"), "failed")
                finish.assert_called_once_with("latest", phase, "failed")
                lock.assert_called_once_with(mock.ANY, fcntl.LOCK_EX | fcntl.LOCK_NB)
                log = worker.log_path.read_text()
                self.assertIn("timed out", log)
                self.assertNotIn("secret", log)
                self.assertNotIn(str(webapp.SCRIPT_DIR), log)
                self.assertEqual("journal recovery deferred" in log, busy)
                if not busy:
                    self.assertEqual(self._signatures(genome), [("old",)] * 4)
                    self.assertEqual(webapp._publication(directory), "pending")

    def test_upload_and_refresh_share_prs_timeout(self):
        import webapp
        with tempfile.TemporaryDirectory() as tmp, mock.patch.object(webapp, "_enter_phase"), \
                mock.patch.object(prs_refresh, "PRS_TIMEOUT", 0.25), \
                mock.patch.object(subprocess, "run") as child:
            Path(tmp, "result.sqlite").touch()
            for phase, limit in (("prs_precompute", 0.25), ("pmids", webapp.LIT_TIMEOUT)):
                webapp._run_step("test", phase, Path(tmp, "log"), Path(tmp), "script.py")
                self.assertEqual(child.call_args.kwargs["timeout"], limit)

    def test_if_stale_skips_fresh_precompute(self):
        """After acquiring the lock, skip work that another run already finished."""
        with tempfile.TemporaryDirectory() as tmp:
            genome, prs = self._dbs(tmp)
            _precompute(genome, prs)
            with mock.patch.object(build_prs_precomputed, "_precompute") as redo:
                rc = build_prs_precomputed.main(["--genome", genome, "--prs", prs,
                                                 "--if-stale"])
            self.assertEqual(rc, 0)
            redo.assert_not_called()

    def test_incomplete_precompute_is_unavailable_even_with_a_matching_signature(self):
        """Without ref_frac a caveat could vanish. Without abs_sum a tie could change
        rank. A matching catalog signature alone cannot make either result usable."""
        for column in ("ref_frac", "abs_sum"):
            with self.subTest(column=column), tempfile.TemporaryDirectory() as tmp:
                genome, prs = self._dbs(tmp)
                _precompute(genome, prs)
                with mock.patch.dict(os.environ, {"GENOME_DB": genome, "PRS_DB": prs}):
                    with closing(sqlite3.connect(genome)) as db:
                        db.execute(f"ALTER TABLE prs_precomputed DROP COLUMN {column}")
                    self.assertFalse(prs_store.precompute_fresh(genome, prs))
                    self.assertFalse(ancestry._has_precomputed_prs())
                    with mock.patch.object(prs_refresh, "refresh_prs_precompute",
                                           return_value=True) as refresh:
                        error = run(polygenic_scores(score_id="PGS_BETA", min_coverage=0.0))
                    self.assertIsInstance(error, ErrorOut)
                    refresh.assert_called_once()
                    self.assertEqual(build_prs_precomputed.main(
                        ["--genome", genome, "--prs", prs, "--if-stale"]), 0)
                    self.assertTrue(prs_store.precompute_fresh(genome, prs))
                    self.assertTrue(ancestry._has_precomputed_prs())

    def test_keep_awake_pings_only_while_work_runs(self):
        env = {"GENOSCOPE_KEEPAWAKE_URL": "http://example.invalid/health",
               "GENOSCOPE_KEEPAWAKE_INTERVAL": "0.05"}
        with mock.patch.dict(os.environ, env), \
                mock.patch("urllib.request.urlopen") as ping:
            with prs_refresh.keep_awake():
                self.assertEqual(prs_refresh._awake_n, 1)
                with prs_refresh.keep_awake():          # re-entrant (job + refresh)
                    self.assertEqual(prs_refresh._awake_n, 2)
                    for _ in range(100):
                        if ping.call_count >= 2:
                            break
                        time.sleep(0.02)
                self.assertEqual(prs_refresh._awake_n, 1)
            self.assertEqual(prs_refresh._awake_n, 0)
            self.assertGreaterEqual(ping.call_count, 2)
            for _ in range(100):                        # loop exits after the last block
                if prs_refresh._awake_thread is None:
                    break
                time.sleep(0.02)
            self.assertIsNone(prs_refresh._awake_thread)
            request = ping.call_args.args[0]
            self.assertEqual(request.full_url, "http://example.invalid/health")
            self.assertEqual(request.get_header(prs_refresh.HOLD_HEADER.capitalize()),
                             prs_refresh.hold_token)

    def test_keep_awake_is_a_no_op_off_fly(self):
        env = {k: v for k, v in os.environ.items()
               if k not in ("FLY_APP_NAME", "GENOSCOPE_KEEPAWAKE_URL")}
        env["GENOSCOPE_KEEPAWAKE_INTERVAL"] = "invalid"
        with mock.patch.dict(os.environ, env, clear=True), \
                mock.patch("urllib.request.urlopen") as ping:
            with prs_refresh.keep_awake():
                pass
        ping.assert_not_called()
        self.assertIsNone(prs_refresh._awake_thread)


def _emitted_prs_caveats():
    """The caveat tokens `read_scores` can attach to a RiskFactor, read out of the
    SOURCE rather than typed here: every string literal appended to a `caveats` list in
    that module. Returns (tokens, appends, literal_appends): the two counts let the
    caller check the scan actually read every append, so an append of a COMPUTED token
    cannot slip through unseen. No count and no token is written out here — a hand-typed
    list is exactly the thing that goes stale when someone adds a caveat."""
    import ast
    import inspect

    from mcp_server import polygenic_scores
    fn = ast.parse(inspect.getsource(polygenic_scores))
    tokens, appends, literal_appends = set(), 0, 0
    for node in ast.walk(fn):
        if not (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr == "append"):
            continue
        target = node.func.value          # `caveats` or `f.caveats`
        if (target.id if isinstance(target, ast.Name)
                else getattr(target, "attr", None)) != "caveats":
            continue
        appends += 1
        literals = {a.value for a in node.args
                    if isinstance(a, ast.Constant) and isinstance(a.value, str)}
        literal_appends += bool(literals)
        tokens |= literals
    return tokens, appends, literal_appends


class PrsCaveatRegistrationTests(unittest.TestCase):
    """`_grade_prs` grades an unclassified caveat D and `_prs_basis` calls it
    "unrecognised ... fail closed". That net is for a token from data or from code nobody
    has classified — a token our own code writes is known by definition, so reaching the
    net with one of ours is a registration bug, and the message is then false about a
    string this repo wrote. These tests make adding a caveat without a grade decision a
    test failure instead of a silent D."""

    def test_every_emitted_caveat_is_registered(self):
        from mcp_server.trait_rules import PRS_CAVEAT_CAP
        tokens, appends, literal_appends = _emitted_prs_caveats()
        self.assertTrue(tokens, "the scan found no caveats.append() at all — it has "
                                "stopped reading the function it is meant to audit")
        self.assertEqual(literal_appends, appends,
                         "a caveat is appended as a computed value, so this scan cannot "
                         "see its token; register it by hand and relax this check")
        self.assertEqual(tokens, set(PRS_CAVEAT_CAP),
                         "PRS_CAVEAT_CAP must hold exactly the tokens "
                         "read_scores emits: decide a grade cap for a new one, or "
                         "drop the stale entry")

    def test_caps_are_from_the_grade_vocabulary(self):
        """A cap is "C", "D" or None (no cap, B reachable). "A" is unreachable for a PGS
        score and "B" would be written as None, so either would be a typo."""
        from mcp_server.trait_rules import PRS_CAVEAT_CAP
        self.assertTrue(set(PRS_CAVEAT_CAP.values()) <= {"C", "D", None},
                        PRS_CAVEAT_CAP)

    def test_grade_table_for_the_registered_tokens(self):
        """Why each cap: the two artifact flags say this genome's READING of the score is
        unreliable, the same kind of statement `low_coverage` makes, so they cap at C like
        it (and so they are reachable at min_evidence='C' instead of only 'D'). The two
        percentile-absent tokens stay D: the grade is also the collapse key, and at B a
        score with no percentile would outrank an interpretable one."""
        from mcp_server.trait_rules import grade_prs as g
        self.assertEqual(g(["homref_sensitive"], None), "C")
        self.assertEqual(g(["platform_sensitive"], None), "C")
        self.assertEqual(g(["platform_sensitive", "palindromic"], None), "C")
        self.assertEqual(g(["no_reference_distribution"], None), "D")
        self.assertEqual(g(["reference_distribution_outdated"], None), "D")
        # an unclassified token still wins over any cap
        self.assertEqual(g(["platform_sensitive", "not_in_the_table"], None), "D")
        self.assertEqual(g([], None), "B")              # unchanged baseline

    def test_basis_no_longer_calls_our_own_token_unrecognised(self):
        """The bug this registration fixes: `platform_sensitive` is the only new token
        that can reach an insight (percentile present, not dropped like
        `homref_sensitive`), and its basis claimed the server did not recognise a string
        the server itself had written."""
        from mcp_server.discovery import _prs_basis
        s = _prs_basis(0.97, ["platform_sensitive"], None)
        self.assertNotIn("unrecognised", s)
        self.assertEqual(s, "published PGS Catalog score; coverage 0.97; "
                            "no validation metric stored")
        self.assertIn("unrecognised caveat 'from_the_data'",
                      _prs_basis(0.97, ["from_the_data"], None))   # the net still works


class PrsPrecomputeSignatureTests(unittest.TestCase):
    """One signature, every reader. `build_prs_precomputed` stamps
    `prs_store.precompute_sig` (catalog + scoring version) and BOTH readers — the
    `polygenic_scores` query and `genome_summary`/`infer_ancestry`'s `next` hint via
    `ancestry._has_precomputed_prs` — must ask with the same string. They once did not: the hint
    compared against a bare `config.catalog_sig`, a comparison that can never be true
    against a stamped row, so the hint vanished on every genome and no test noticed."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.genome = os.path.join(cls.tmp, "genome.db")
        cls.prs = os.path.join(cls.tmp, "prs.db")
        _build_genome(cls.genome)
        _build_prs(cls.prs)
        _precompute(cls.genome, cls.prs)
        cls._prev = {k: os.environ.get(k) for k in ("GENOME_DB", "PRS_DB")}
        os.environ["GENOME_DB"], os.environ["PRS_DB"] = cls.genome, cls.prs

    @classmethod
    def tearDownClass(cls):
        for k, v in cls._prev.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def stored_sigs(self):
        with closing(sqlite3.connect(self.genome)) as c:
            return {r[0] for r in c.execute(
                "SELECT DISTINCT catalog_sig FROM prs_precomputed")}

    def test_the_writer_stamps_the_shared_signature(self):
        self.assertEqual(self.stored_sigs(), {prs_store.precompute_sig(self.prs)})

    def test_a_bare_catalog_sig_never_matches_a_stamped_row(self):
        """Why the drift was invisible: the two formats differ only by a suffix, so a
        reader using the wrong one gets zero rows instead of an error."""
        from mcp_server import config
        bare = config.catalog_sig(self.prs)
        self.assertNotIn(bare, self.stored_sigs())
        self.assertTrue(next(iter(self.stored_sigs())).startswith(bare + ":v"))

    def test_both_readers_see_this_genome_as_precomputed(self):
        """The exact assertion that was false: a genome `polygenic_scores` can serve must
        also be `precomputed` to the `next`-hint reader."""
        self.assertIsInstance(run(polygenic_scores(score_id="PGS_BETA",
                                                   min_coverage=0.0)), PrsOut)
        self.assertTrue(ancestry._has_precomputed_prs())

    def test_both_readers_go_stale_together_on_a_version_bump(self):
        """The anti-drift guarantee: one helper feeds both readers, so a scoring-version
        change invalidates them in lock step. If a reader built its own signature, this
        is where the two would disagree."""
        with mock.patch.object(scoring, "SCORING_VERSION", 9999), \
                mock.patch("mcp_server.prs_refresh.refresh_prs_precompute",
                           return_value=False) as refresh:
            self.assertFalse(ancestry._has_precomputed_prs())
            self.assertIsInstance(run(polygenic_scores(score_id="PGS_BETA",
                                                       min_coverage=0.0)), ErrorOut)
        refresh.assert_called_once()
        self.assertTrue(ancestry._has_precomputed_prs())        # restored with the version


class PrsResponseBudgetTests(unittest.TestCase):
    """`PrsOut` is a `Capped` model, so `cap_response` must keep even the widest possible
    response inside `config.max_response_chars()`. Pinned here because the two caveat
    tokens this spec adds (`platform_sensitive`, `reference_distribution_outdated`, the
    longest names in the set) widen every factor, and `validation` widens it further: a
    single factor that no longer fits would turn a normal query into a
    `response_too_large` hard error instead of a shed page."""

    @staticmethod
    def _widest_factor(i):
        from mcp_server.schemas import PrsEvidence, PrsHeadline, PrsValidation, RiskFactor
        anc = ["AFR", "AMR", "EAS", "EUR", "SAS", "not reported"]
        return RiskFactor(
            score_id=f"PGS{i:06d}", trait_reported="x" * 200,
            trait_efo=",".join(f"EFO_{j:07d}" for j in range(8)),
            topics=[f"topic {j}" for j in range(12)], weight_type="OR",
            raw_score=-1.234567, variants_used=1234567, variants_mapped=1234567,
            variants_total=1234567, coverage=0.9123, percentile=99.9,
            evidence=PrsEvidence(**dict.fromkeys(scoring.EvidenceCounts._fields, 1234567)),
            reference_population="EUR", ancestry_flag="reference_population_mismatch",
            # every token the tool can emit, longest first
            caveats=["reference_distribution_outdated", "not_evaluated_in_population",
                     "no_reference_distribution", "no_published_evaluation",
                     "platform_sensitive", "homref_sensitive", "low_coverage",
                     "palindromic"],
            validation=PrsValidation(
                evaluations=99, external_evaluations=98, ancestries=anc,
                matches_population=False,
                headline=PrsHeadline(metric="AUROC (covariate-adjusted)", estimate=0.812,
                                     ci_lower=0.801, ci_upper=0.823, n=123456,
                                     ancestry="European", external=True, pmid="12345678"),
                note=f"evaluated only in {', '.join(anc)} samples; none in EUR"),
            other_scores_for_trait=42)

    def test_widest_response_stays_inside_the_cap(self):
        from mcp_server import config
        from mcp_server.tool_guard import cap_response
        budget = config.max_response_chars()
        self.assertEqual(budget, 100000)
        out = PrsOut(total_matches=100,
                     factors=[self._widest_factor(i) for i in range(100)],
                     next=["infer_ancestry()", "discover(lens='polygenic_extremes')"],
                     notes=["results collapsed to one score per trait (the best-graded, "
                            "then highest coverage); call without best_per_trait for "
                            "every score of a trait (see other_scores_for_trait)"])
        capped = cap_response(out, {"offset": 0})
        self.assertIsInstance(capped, PrsOut)      # never a response_too_large error
        self.assertLessEqual(len(capped.model_dump_json()), budget)
        self.assertTrue(capped.truncated)          # shed, not hard-errored
        self.assertGreater(len(capped.factors), 0)

    def test_one_widest_factor_fits_whole(self):
        """The limit case `cap()` cannot shed its way out of: a page of one."""
        from mcp_server import config
        from mcp_server.tool_guard import cap_response
        out = PrsOut(total_matches=1, factors=[self._widest_factor(0)])
        capped = cap_response(out, {"offset": 0})
        self.assertIsInstance(capped, PrsOut)
        self.assertFalse(capped.truncated)
        self.assertLessEqual(len(capped.model_dump_json()),
                             config.max_response_chars())


if __name__ == "__main__":
    unittest.main()
