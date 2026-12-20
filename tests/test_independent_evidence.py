"""Offline comparisons with reviewed sources. See tests/data/evidence/README.md.

    python -m unittest -v tests.test_independent_evidence
"""
from __future__ import annotations

import asyncio
import csv
import hashlib
import io
import json
import os
import sqlite3
import subprocess
import tempfile
import unittest
from contextlib import closing, redirect_stdout
from itertools import permutations
from pathlib import Path
from unittest.mock import patch

import build_callable_regions
import build_clinvar
import build_prs_models
import build_prs_precomputed
import webapp
from evals.semantic_retrieval_eval import frozen_eval
from mcp_server import clinical, config, pgx, scoring, tools
from mcp_server.coverage import build_coverage_lookup
from mcp_server.schemas import ErrorOut, PrsOut, VariantsOut
from tests.test_clinical_variants import g, make_gencc, make_vcf, rec
from tests.test_e2e_ingest import GRCH37_CHR1_LENGTH, _write_fasta

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data" / "evidence"
MANIFEST_HASH = "f1202ab3751a9a4b8b4ca301f291ea629b70e0365c786c558bd9058299dbebdc"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(*cmd):
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if result.returncode:
        raise AssertionError(f"{cmd[0]} failed: {result.stdout}\n{result.stderr}")


class IndependentEvidence(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(config, "SCRIPT_DIR", self.root))
        self.enterContext(patch.dict(os.environ, GENOME_DB="", PRS_PERF_DB="",
                                     GENOSCOPE_USAGE_LOG="off"))
        manifest = DATA / "manifest.json"
        self.assertEqual(sha256(manifest), MANIFEST_HASH, "review sources before repinning")
        self.manifest = json.loads(manifest.read_text())
        for name, digest in self.manifest["sha256"].items():
            self.assertEqual(sha256(DATA / name), digest, name)
        self.assertEqual(self.manifest["exclusions"], [])
        self.assertEqual(self.manifest["samples"], 1)

    def compare(self, label, actual, expected, abstain=()):
        """Count expected abstentions separately. Any unexpected result fails."""
        self.assertTrue(expected, label)
        correct = {k for k in actual.keys() & expected.keys() if actual[k] == expected[k]}
        abstentions = len(correct.intersection(abstain))
        print(f"{label} n={len(expected)} matches={len(correct) - abstentions} "
              f"mismatches={len(actual.keys() | expected.keys()) - len(correct)} "
              f"abstentions={abstentions}")
        self.assertEqual(actual, expected, label)

    def publish(self, job, annotated, raw, bed, *, from_catalog=False):
        genome = job / "result.sqlite"
        counts = webapp.parse_to_sqlite(annotated, genome, {"published_ns": "pending", "build": "GRCh37"},
                                        annotated=from_catalog)
        build_callable_regions.build(bed, genome, vcf_path=raw)
        self.assertIsNone(config.genome_db_path())
        webapp._publish_result(job)
        self.assertEqual(config.genome_db_path(), str(genome))
        return genome, counts

    def benchmark(self):
        """Shared-source cache and worksheet. Tests normalization, not ID accuracy."""
        job = self.root / "uploads" / "benchmark"
        job.mkdir(parents=True)
        reference = job / "hg19.fa"
        sequence = "".join((DATA / "hg19.txt").read_text().splitlines())
        self.assertEqual(len(sequence), 1667371 - 1663395)
        for pos in (1665613, 1665632, 1665659):
            self.assertEqual(sequence[pos - 1663396], "A", f"PRS reference at {pos}")
        _write_fasta(reference, {"chr1": "N" * 1663395 + sequence},
                     chr1_length=GRCH37_CHR1_LENGTH)
        run("bgzip", reference)
        run("samtools", "faidx", job / "hg19.fa.gz")

        expected = {}
        cache = job / "sites.vcf"
        with (DATA / "truth.tsv").open() as truth, cache.open("w") as out:
            out.write(f"##fileformat=VCFv4.2\n##contig=<ID=chr1,length={GRCH37_CHR1_LENGTH}>\n"
                      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for chrom, pos, rsid, ref, alt, gt, dp, gq in csv.reader(truth, delimiter="\t"):
                chrom = "chr" + chrom
                if rsid != ".":
                    out.write(f"{chrom}\t{pos}\t{rsid}\t{ref}\t{alt}\t.\t.\t.\n")
                # GIAB 1/2 has one copy of each insertion. Splitting preserves
                # haplotype order, replacing the other index with zero.
                if "," in alt:
                    self.assertEqual((pos, alt, gt), ("1666447", "GGTTT,GTTTT", "1/2"))
                    split = [("GGTTT", "1/0"), ("GTTTT", "0/1")]
                else:
                    split = [(alt, gt)]
                for allele, genotype in split:
                    expected[int(pos), allele] = (chrom, None if rsid == "." else rsid,
                                                   ref, genotype, int(dp), int(gq))
        self.assertEqual(len(expected), self.manifest["normalized_calls"])
        self.assertEqual(len({p for p, _ in expected}), self.manifest["source_calls"])
        run("bgzip", cache)
        run("tabix", "-p", "vcf", job / "sites.vcf.gz")
        annotated = job / "annotated.vcf.gz"
        raw = DATA / "hg002.vcf.in"
        run("bash", ROOT / "annotate_vcf.sh", raw, annotated,
            job / "hg19.fa.gz", job / "sites.vcf.gz")
        genome, counts = self.publish(job, annotated, raw, DATA / "mask.bed", from_catalog=True)
        self.assertEqual(counts, (25, 23))
        return genome, expected

    def test_grch37_normalization_and_callable_boundaries(self):
        genome, expected = self.benchmark()
        with closing(sqlite3.connect(genome)) as db:
            rows = db.execute("SELECT pos,alt,chrom,rsid,ref,gt,dp,gq FROM variants").fetchall()
        self.assertEqual(len(rows), len(expected))
        self.compare("GIAB SQLite", {(p, a): tuple(v) for p, a, *v in rows}, expected)
        actual = {}
        for pos in sorted({p for p, _ in expected}):
            result = asyncio.run(tools.query_variant(chrom="1", pos=pos))
            self.assertIsInstance(result, VariantsOut)
            self.assertEqual(result.total_matches, 2 if pos == 1666447 else 1)
            for v in result.variants:
                self.assertEqual(v.pos, pos)
                self.assertNotIn((pos, v.alt), actual)
                actual[pos, v.alt] = (v.chrom, v.rsid, v.ref, v.gt, v.dp, v.gq)
        self.compare("GIAB MCP", actual, expected)
        statuses = self.manifest["absent_calls"]
        absent = {p: status for status, sites in statuses.items() for p in sites}
        actual = {}
        for pos in absent:
            result = asyncio.run(tools.query_variant(chrom="chr1", pos=pos))
            self.assertIsInstance(result, VariantsOut)
            self.assertEqual((result.total_matches, result.variants), (0, []))
            actual[pos] = result.status
        self.compare("GIAB mask", actual, absent, statuses["no_coverage"])

    def test_synthetic_cross_chromosome_placements_and_boundaries(self):
        worksheet = json.loads((DATA / "placement.json").read_text())
        self.assertEqual(worksheet["excluded_queries"], [])
        job = self.root / "uploads" / "placement"
        job.mkdir(parents=True)
        raw, passed = DATA / "placement.vcf.in", job / "passed.vcf"
        records = [line.split("\t") for line in raw.read_text().splitlines()
                   if not line.startswith("#")]
        self.assertEqual(len(records), worksheet["source_calls"])
        self.assertEqual([[r[0], int(r[1]), r[6]] for r in records if r[6] != "PASS"],
                         worksheet["excluded_from_pass"])
        run("bcftools", "view", "-f", "PASS", "-Ov", "-o", passed, raw)
        _, counts = self.publish(job, passed, raw, DATA / "placement.bed")
        calls = worksheet["calls"]
        self.assertEqual(counts, (len(calls), 0))

        def decision(**query):
            result = asyncio.run(tools.query_variant(**query))
            if isinstance(result, ErrorOut):
                self.assertEqual(result.entity, "variant")
                if result.error_type == "insufficient_evidence":
                    self.assertIn("chrom", result.suggestion)
                    self.assertIn("pos", result.suggestion)
                return [result.error_type, None]
            self.assertIsInstance(result, VariantsOut)
            self.assertEqual(result.total_matches, len(result.variants))
            if result.variants:
                sites = []
                for v in result.variants:
                    site = f"{v.chrom}:{v.pos}"
                    self.assertEqual([v.ref, v.alt, v.gt, v.dp, v.gq], calls[site], site)
                    sites.append(site)
                return [result.status, sorted(sites)]
            return [result.status, result.region_mean_dp]

        expected = {site: ["variant", [site]] for site in calls} | worksheet["boundaries"]
        actual = {}
        for site in expected:
            chrom, pos = site.split(":")
            actual[site] = decision(chrom=chrom, pos=int(pos))
        self.compare("Synthetic coordinates", actual, expected,
                     [s for s, (status, _) in expected.items()
                      if status not in ("variant", "homozygous_reference")])

        catalog = self.root / "placements.db"
        os.environ["SNPEDIA_DB"] = str(catalog)
        actual, expected = {}, {}
        with closing(sqlite3.connect(catalog)) as db:
            db.execute("CREATE TABLE snpedia_loci(rsid, chrom, pos, ref, alt)")
            for rsid, case in worksheet["placements"].items():
                expected[rsid] = case["expected"]
                for order in sorted(set(permutations(case["sites"]))):
                    with db:
                        db.execute("DELETE FROM snpedia_loci")
                        for site in order:
                            chrom, pos = site.split(":")
                            db.execute("INSERT INTO snpedia_loci VALUES (?,?,?,'G',?)",
                                       (rsid, chrom, int(pos), case["alt"]))
                    actual[rsid] = decision(rsid=rsid)
                    self.assertEqual(actual[rsid], expected[rsid], (rsid, order))
        self.compare("Synthetic placements", actual, expected,
                     [r for r, (status, _) in expected.items() if status == "insufficient_evidence"])

    def test_prs_worksheet_before_and_after_coverage_change(self):
        genome, _ = self.benchmark()
        prs = self.root / "prs.db"
        os.environ["PRS_DB"] = str(prs)
        with closing(sqlite3.connect(prs)) as db, db:
            build_prs_models.create_schema(db)
            db.execute("INSERT INTO prs_scores VALUES "
                       "('PGS1','Worksheet',NULL,'beta',3,'GRCh37',NULL)")
            db.executemany("INSERT INTO prs_models VALUES ('PGS1','1',?,?,?,?,?,'A')", [
                (1665613, "G", "A", 0.40, 0.2),
                (1665632, "A", "G", -0.10, 0.8),
                (1665659, "G", "A", 0.75, 0.2)])
            db.row_factory = sqlite3.Row
            models = db.execute("SELECT * FROM prs_models ORDER BY pos").fetchall()

        # 0.40*1 - 0.10*2 + 0.75*(2*0.20) = 0.50. Measuring reference
        # at the third site replaces the last contribution with zero.
        for score, used, coverage in [(0.50, 2, 0.6667), (0.20, 3, 1.0)]:
            if used == 3:
                changed = self.root / "expanded.bed"
                changed.write_text((DATA / "mask.bed").read_text().replace(
                    "1665641\t1665676\tno_coverage", "1665641\t1665676\tcallable"))
                build_callable_regions.build(changed, genome)
            with closing(sqlite3.connect(genome)) as db:
                db.row_factory = sqlite3.Row
                by_pos = {("1", 1665613): [scoring.GenomeCall(*row) for row in db.execute(
                    "SELECT ref, alt, gt FROM variants WHERE pos=1665613")]}
                callable_at = build_coverage_lookup(db)
                result = scoring.score_evidence(models, by_pos, "beta", callable_at)
                # Compare the three terms separately so offsetting errors cannot cancel.
                contributions = [scoring.score_evidence([m], by_pos, "beta", callable_at).raw
                                 for m in models]
                self.assertEqual([round(c, 6) for c in contributions],
                                 [0.40, -0.20, 0.30 if used == 2 else 0.0])
            with redirect_stdout(io.StringIO()):
                self.assertEqual(build_prs_precomputed.main(
                    ["--genome", str(genome), "--prs", str(prs)]), 0)
            with closing(sqlite3.connect(genome)) as db:
                stored, = db.execute("SELECT raw_score, variants_used, variants_mapped "
                                     "FROM prs_precomputed WHERE score_id='PGS1'")
            public = asyncio.run(tools.polygenic_scores(score_id="PGS1"))
            self.assertIsInstance(public, PrsOut)
            factor, = public.factors
            self.assertEqual((factor.score_id, factor.variants_total, factor.coverage),
                             ("PGS1", 3, coverage))
            actual = {"direct": (result.raw, result.counts.used, result.mapped), "stored": stored,
                      "public": (factor.raw_score, factor.variants_used, factor.variants_mapped)}
            rounded = {k: (round(s, 6), u, m) for k, (s, u, m) in actual.items()}
            self.compare(f"PRS {used}/3", rounded,
                         dict.fromkeys(("direct", "stored", "public"), (score, used, 3)))

    def test_clinical_and_pgx_published_rules(self):
        """Synthetic controls independent of HG002. See the pinned rule sources."""
        catalog = self.root / "clinvar.db"
        vcf, gencc = self.root / "clinvar.vcf.gz", self.root / "gencc.tsv"
        make_vcf(vcf, [rec(6, 26093141, 9, "G", "A", gene="HFE:3077", rs="1800562",
                           cond="Hereditary_hemochromatosis", disdb="MONDO:MONDO:0021001")])
        make_gencc(gencc, [g("HFE", mondo="MONDO:0021001")])
        build_clinvar.build_catalog(str(vcf), str(gencc), str(catalog), log=lambda *args: None)
        os.environ["CLINVAR_DB"] = str(catalog)
        bed = self.root / "control.bed"
        bed.write_text("chr6\t26093140\t26093141\tcallable\n"
                       "chr7\t99200000\t99300000\tcallable\n")
        # ACMG SF v3.3 reports HFE C282Y only in homozygotes.
        hfe_expected = {
            "supplied": [("rs1800562", "0/1", "heterozygous", False)],
            "one": [("rs1800562", "0/1", "heterozygous", False)],
            "two": [("rs1800562", "1/1", "homozygous", True)],
            "tie": [],
        }
        # The GRCh37 reference C encodes *3. A conflict at the sole
        # informative site leaves all three possible pairs unresolved.
        cyp_expected = {
            "supplied": ("C/C", ["*3/*3"], "Poor Metabolizer"),
            "one": ("measured", "C/C", ["*3/*3"], "Poor Metabolizer"),
            "two": ("measured", "C/T", ["*1/*3"], "Intermediate Metabolizer"),
            "tie": ("conflicting", None, ["*1/*1", "*1/*3", "*3/*3"], None),
        }
        hfe_calls, cyp_calls = {}, {}
        for name, hfe, cyp in [("supplied", ["0/1"], []), ("one", ["0/1"], ["0/0"]),
                               ("two", ["1/1"], ["0/1"]),
                               ("tie", ["0/1", "1/1"], ["0/1", "1/1"])]:
            job = self.root / name / "uploads" / "control"
            job.mkdir(parents=True)
            raw = job / "control.vcf"
            header = (DATA / "hg002.vcf.in").read_text().split("#CHROM")[0]
            raw.write_text(header + "##contig=<ID=chr6,length=171115067>\n"
                           "##contig=<ID=chr7,length=159138663>\n"
                           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONTROL\n"
                           + "".join(f"{loc}\t60\tPASS\t.\tGT:DP:GQ\t{gt}:30:60\n"
                                     for loc, calls in [
                                         ("chr6\t26093141\trs1800562\tG\tA", hfe),
                                         ("chr7\t99270539\trs776746\tC\tT", cyp)]
                                     for gt in calls))
            with patch.object(config, "SCRIPT_DIR", self.root / name):
                genome, _ = self.publish(job, raw, raw, bed)
                with closing(sqlite3.connect(genome)) as db:
                    rows = db.execute("SELECT gt FROM variants "
                                      "WHERE chrom='chr7' AND pos=99270539").fetchall()
                if name == "one":
                    self.assertEqual(rows, [("0/0",)])
                if name == "supplied":
                    self.assertEqual(rows, [])
                clin = asyncio.run(clinical.clinical_variants(gene="HFE"))
                drug = asyncio.run(pgx.pharmacogenomics(gene="CYP3A5"))
            self.assertIsInstance(clin, clinical.ClinicalVariantsOut)
            self.assertIsInstance(drug, pgx.PgxOut)
            gene, = drug.genes
            site, = [s for s in gene.sites if s.rsid == "rs776746"]
            self.assertTrue(site.inverted)
            hfe_calls[name] = [(f.rsid, f.gt, f.zygosity, f.acmg_reportable)
                               for f in clin.findings]
            interpretation = (site.genotype, sorted(d.diplotype for d in gene.diplotypes),
                              gene.phenotype)
            # Supplied coverage checks inversion and interpretation only.
            # The PGx provenance suite owns the separate inference label.
            cyp_calls[name] = interpretation if name == "supplied" else (site.call, *interpretation)
            if name == "tie":
                self.assertEqual((clin.total_matches, clin.acmg.reportable_findings), (0, 0))
                self.assertIn("undetermined", " ".join(clin.notes))
                self.assertEqual(gene.sites_undetermined, 1)
        self.compare("Clinical", hfe_calls, hfe_expected, ["tie"])
        self.compare("PGx", cyp_calls, cyp_expected, ["tie"])

    def test_ranked_retrieval_and_paging(self):
        asyncio.run(frozen_eval())
