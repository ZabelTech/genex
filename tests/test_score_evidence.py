"""Synthetic PRS evidence through upload, refresh and both MCP transports."""
import asyncio
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from tests.prs_oracle import observed_panel
import build_prs_models as catalog
import build_prs_precomputed as builder
from mcp_server import config, prs_store, tools


def score(db, sid, total, positions, panel):
    db.execute("INSERT INTO prs_scores VALUES (?, 'Synthetic', 'EFO_X', 'beta', ?, 'GRCh37', NULL)",
               (sid, total))
    db.executemany("INSERT INTO prs_models VALUES (?, '3', ?, 'G', 'A', 1, 0.8, 'A')",
                   [(sid, p) for p in positions])
    db.execute("INSERT INTO prs_distributions VALUES (?, 'EUR', ?, 'synthetic', ?)",
               (sid, observed_panel(panel), len(panel)))


def upload_cases():
    from tests.test_reference_bundle import UPLOAD_VCF

    header, het, chr1 = UPLOAD_VCF.rstrip().rsplit("\n", 2)
    header += '\n'
    hom = het.replace("0/1", "0/0")
    missing = header + chr1 + "\n"
    yield "absent", missing, None, {"assumed": 1}, 0, None, "no_support"
    yield "gap", missing, "no_coverage", {"imputed": 1, "no_coverage": 1}, 1.6, None, "no_coverage"
    yield "zero", missing, "0", {"imputed": 1, "no_coverage": 1}, 1.6, None, "no_coverage"
    yield "reference", UPLOAD_VCF.replace(het, hom), None, {"observed": 1}, 0, 2, None
    yield "het", UPLOAD_VCF, None, {"observed": 1}, 1, 20, None
    yield "supplied", missing, "callable", {"supplied_reference": 1}, 0, 2, None
    flanks = (het.replace("3\t5\t.\tA\tG", "3\t4\t.\tG\tA") + "\n"
              + het.replace("3\t5\t.\tA", "3\t6\t.\tT"))
    yield ("estimated", UPLOAD_VCF.replace(het, flanks), None,
           {"assumed": 1, "estimated": 1}, 0, None, "estimated_coverage")
    failed = UPLOAD_VCF.replace(het, het.replace("PASS", "LowQual")).replace(
        "#CHROM", '##FILTER=<ID=LowQual,Description="failed">\n#CHROM')
    yield "filtered", failed, "callable", {"imputed": 1, "filtered": 1}, 1.6, None, "filtered"
    conflict = UPLOAD_VCF.replace(het, het + "\n" + hom)
    yield ("conflict", conflict, "callable", {"imputed": 1, "unresolved_split": 1},
           1.6, None, "unresolved_split")


class ScoreEvidenceTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.prs = str(self.root / "prs.db")
        self.genome = str(self.root / "genome.db")
        self.missing = self.root / "absent"
        self.enterContext(patch.dict(os.environ, GENOME_DB=self.genome, PRS_DB=self.prs,
                                     PRS_PERF_DB=str(self.missing), SNPEDIA_DB=str(self.missing),
                                     ALLELE_FREQ_SITES=str(self.missing), GENOSCOPE_USAGE_LOG="off",
                                     GENOSCOPE_KEEPAWAKE_URL="", FLY_APP_NAME=""))
        with closing(sqlite3.connect(self.prs)) as db, db:
            catalog.create_schema(db)
            db.execute("INSERT INTO prs_meta VALUES ('distributions_version','5')")

    def test_upload_to_both_transports(self):
        # The mounted app's MCP session manager accepts one lifespan per process.
        if __name__ != "__main__":
            run = subprocess.run([sys.executable, "-m", "tests.test_score_evidence",
                                  "ScoreEvidenceTests.test_upload_to_both_transports"],
                                 capture_output=True, text=True, timeout=180)
            self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
            return
        from fastapi.testclient import TestClient
        import webapp
        from tests.interface_contract import http_connection, stdio_connection
        from tests.test_e2e_ingest import _build_reference, _build_dbsnp, GRCH37_CHR1_LENGTH
        from tests.test_enrichment_policy import CHILD_GUARD
        from tests.test_publication_sessions import Connection
        from tests.test_reference_bundle import CATALOG_VCF

        with closing(sqlite3.connect(self.prs)) as db, db:
            score(db, "PGS1", 1, [5], [0] + [1] * 8 + [2] * 16)
        ref = self.root / "ref"
        ref.mkdir()
        _build_reference(ref / "GRCh37_chr.fa", chr1_length=GRCH37_CHR1_LENGTH)
        _build_dbsnp(ref / "dbsnp_GRCh37_chr.vcf", CATALOG_VCF)
        self.enterContext(patch.dict(os.environ, GENOME_DB="", GENOSCOPE_REQUIRE_AUTH="0"))
        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.object(webapp, "UPLOADS", self.root / "uploads"))
        self.enterContext(patch.object(webapp, "LITVAR_DB", self.missing))
        self.enterContext(patch.object(webapp, "SNPEDIA_DB", self.missing))
        pool = self.enterContext(ThreadPoolExecutor(max_workers=1))
        self.enterContext(patch.object(webapp, "_executor", pool))
        client = self.enterContext(TestClient(webapp.app, base_url="http://127.0.0.1:8000"))
        setup = ("from mcp_server import config\nfrom pathlib import Path\n"
                 f"config.SCRIPT_DIR=Path({str(self.root)!r})")
        (self.root / "sitecustomize.py").write_text(CHILD_GUARD)
        trace = self.root / "attempts"
        for name, vcf, bed, counts, raw, pct, reason in upload_cases():
            with self.subTest(case=name):
                files = {"file": ("sample.vcf", vcf)}
                if bed:
                    files["coverage"] = ("supplied.bed", f"chr3\t4\t5\t{bed}\n")
                with patch.dict(os.environ, ATTEMPTS=str(trace), STUB_HTTP="0",
                                PYTHONPATH=os.pathsep.join((str(self.root), str(webapp.SCRIPT_DIR)))):
                    response = client.post("/upload", files=files)
                    self.assertEqual(response.status_code, 202, response.text)
                    pool.submit(lambda: None).result(timeout=45)
                job = response.json()["job_id"]
                status = client.get(f"/status/{job}").json()
                self.assertEqual(status["state"], "done", status)
                self.assertEqual(client.get("/current").json()["active_job_id"], job)
                self.assertTrue(prs_store.current_revision())
                # A session binds to its publication at initialization.
                for mode, transport in (("http", http_connection(client)),
                                        ("stdio", stdio_connection(setup=setup))):
                    with self.subTest(transport=mode), transport as send:
                        session = Connection(send)
                        session.initialize()
                        self.check_responses(session, counts, raw, pct, reason)
        self.assertEqual([line for line in trace.read_text().splitlines()
                          if not line.endswith(" started")], [])

    def check_responses(self, session, counts, raw, pct, reason):
        result = session.tool("polygenic_scores", population="EUR")
        self.assertEqual(result.get("total_matches"), 1, result)
        factor, = result["factors"]
        self.assertEqual({k: n for k, n in factor["evidence"].items() if n}, counts)
        self.assertEqual(factor["raw_score"], raw)
        supported = int(pct is not None)
        self.assertEqual((factor["variants_used"], factor["coverage"]), (supported, supported))
        self.assertEqual(factor.get("rank_withheld_reason"), reason)
        self.assertEqual(factor.get("percentile"), pct)
        strict = session.tool("polygenic_scores", population="EUR", min_coverage=1)
        self.assertEqual(strict["factors"], [factor] if supported else [])
        deck = session.tool("discover", lens="polygenic_extremes", population="EUR",
                            min_evidence="B")
        self.assertEqual(deck["base_rate"]["traits_evaluated"], supported)
        self.assertEqual(deck["total_matches"], int(pct == 2))
        if pct == 2:
            insight, = deck["insights"]
            self.assertEqual((insight["id"], insight["evidence"]["grade"]), ("PGS1", "B"))
            if "supplied_reference" in counts:
                self.assertIn("supplied coverage 1", insight["evidence"]["basis"])
        else:
            notes = " ".join(deck["notes"])
            self.assertIn("no trait in a tail" if supported else "no eligible percentile", notes)
        summary = session.tool("genome_summary")["annotation"]
        self.assertEqual(summary["polygenic_scores_evaluated"], supported)
        self.assertEqual(summary["polygenic_scores_withheld"], 1 - supported)

    def test_published_denominator_applies_before_filtering_collapse_and_summary(self):
        from webapp import DDL

        with closing(sqlite3.connect(self.genome)) as db, db:
            db.executescript(DDL)
            db.execute("INSERT INTO meta VALUES ('build','GRCh37'),('total_variants','91')")
            db.executemany("INSERT INTO variants(chrom,pos,ref,alt,filter,gt) "
                           "VALUES ('3',?,'A','G','PASS','0/1')", [(p,) for p in range(1, 92)])
        with closing(sqlite3.connect(self.prs)) as db, db:
            for n in (89, 90, 91):
                # Of 100 published terms, two were lost in harmonisation.
                # All unobserved terms are assumed A/A, contributing zero.
                positions = [*range(1, n + 1), *range(101, 101 + 98 - n)]
                score(db, f"PGS{n}", 100, positions, [89, 90, 91, 92])
            for i, invalid in enumerate((None, 0, -1, "invalid", 1)):
                score(db, f"BAD{i}", invalid, [1, 2], [1, 2])
        self.assertEqual(builder.main([]), 0)
        out = asyncio.run(tools.polygenic_scores(population="EUR"))
        self.assertEqual(out._revision, prs_store.current_revision())
        self.assertNotIn("_revision", out.model_dump())
        self.assertEqual(out.total_matches, 8)
        self.assertIn("assumed", " ".join(out.notes))
        by_id = {f.score_id: f for f in out.factors}
        for n, rank in ((89, None), (90, 37.5), (91, 62.5)):
            f = by_id[f"PGS{n}"]
            self.assertEqual((f.variants_used, f.variants_mapped, f.variants_total), (n, 98, 100))
            self.assertEqual((f.evidence.observed, f.evidence.assumed), (n, 98 - n))
            self.assertEqual((f.raw_score, f.coverage, f.percentile), (n, n / 100, rank))
            self.assertEqual(f.rank_withheld_reason, "insufficient_support" if n == 89 else None)
        for i in range(5):
            f = by_id[f"BAD{i}"]
            self.assertIsNone(f.coverage)
            self.assertIsNone(f.percentile)
            self.assertEqual(f.rank_withheld_reason,
                             "inconsistent_counts" if i == 4 else "invalid_denominator")
        strict = asyncio.run(tools.polygenic_scores(min_coverage=0.9))
        self.assertEqual({f.score_id for f in strict.factors}, {"PGS90", "PGS91"})
        kept = asyncio.run(tools.polygenic_scores(best_per_trait=True))
        self.assertEqual((kept.factors, kept.ranked_excluded), ([], 2))
        deck = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
        self.assertEqual(deck.base_rate.traits_evaluated, 0)
        self.assertEqual(deck.total_matches, 0)
        summary = asyncio.run(tools.genome_summary()).annotation
        self.assertEqual((summary.polygenic_scores_evaluated, summary.polygenic_scores_withheld),
                         (2, 6))

    def test_discovery_fixture_still_gains_two_extremes_after_refresh(self):
        from mcp_server import prs_refresh
        from tests.test_discover import build_world, use, _PRS_MINI

        paths = build_world(self.root / "world", prs=_PRS_MINI, precompute=False)
        query = {"lens": "highlights", "population": "EUR", "limit": 4}
        with use(paths):
            self.assertIsNone(prs_store.current_revision())
            with patch.object(prs_refresh, "refresh_prs_precompute", return_value=False):
                before = asyncio.run(tools.discover(**query))
            self.assertEqual(before.total_matches, 14)
            prs_refresh._run_precompute(paths["genome"], paths["prs"])
            self.assertTrue(prs_store.current_revision())
            after = asyncio.run(tools.discover(**query))
            self.assertEqual(after.total_matches, 16)
            extremes = asyncio.run(tools.discover(lens="polygenic_extremes", population="EUR"))
            self.assertEqual({item.id for item in extremes.insights}, {"PGS030", "PGS031"})



if __name__ == "__main__":
    unittest.main()
