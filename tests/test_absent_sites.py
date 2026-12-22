"""One genome, one empty site, every tool that could report the reference there.

A variants-only VCF has no row for a reference site, for an unread one and for a base
that a deletion removes. Each tool used to tell them apart on its own, so the same
genome was "reference" in one answer and unread in another. The table below is the
contract (specs/mcp.spec.md, "Sites without a row"). Run with
python -m unittest tests.test_absent_sites.
"""

import contextlib
import io
import os
import sqlite3
import tempfile
import unittest
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import build_callable_regions
import build_prs_models
import build_prs_precomputed
import estimate_callable_regions
import webapp
from mcp_server import discovery, lineage, pgx, variant_lookup
from mcp_server.errors import NotFound
from mcp_server.genome_context import GenotypeContext, determine_genotype
from mcp_server.scoring import EvidenceCounts

SNP = {"rsid": "rs1", "chrom": "2", "pos": 5000, "ref": "A", "alt": "G", "strand": "+"}
PGX = {"id": "one", "rsid": "rs1", "chrom": "2", "pos37": 5000, "ref37": "A", "type": "snv",
       "alts37": ["G"], "min": {"G": ("A", "G")}}
READERS = ("trait", "model", "archaic", "pgx", "score", "query_variant")
# "supplied" and "assumed" both read the reference. "unknown" must not.
SUPPLIED = dict.fromkeys(READERS, "supplied")
UNKNOWN = dict.fromkeys(READERS, "unknown")
# A raw lookup never assumes. A score keeps the panel's arithmetic for an absent site
# and reports it as assumed, whatever the size of the upload.
ASSUMED = {**dict.fromkeys(READERS, "assumed"), "query_variant": "unknown"}
SMALL_UPLOAD = {**UNKNOWN, "score": "assumed"}


class AbsentSites(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.path = self.root / "result.sqlite"
        self.enterContext(patch.dict(os.environ, GENOME_DB=str(self.path)))
        self.prs = self.root / "prs.db"
        with closing(sqlite3.connect(self.prs)) as db, db:
            build_prs_models.create_schema(db)
            db.execute("INSERT INTO prs_scores VALUES ('one','one',NULL,'beta',1,'GRCh37',NULL)")
            db.execute("INSERT INTO prs_models VALUES ('one','2',5000,'G','A',1,.5,'A')")

    def genome(self, rows=(), *, wgs=True, bed=None, vcf=None):
        """rows: (pos, ref, alt, gt) on chr2, as the uploader stores them. A track comes
        from the real builders: `bed` is a supplied file, `vcf` is estimated from calls."""
        self.path.unlink(missing_ok=True)
        with closing(sqlite3.connect(self.path)) as db, db:
            db.executescript(webapp.DDL)
            db.executemany(
                "INSERT INTO variants(chrom,pos,ref,alt,gt,filter,dp,gq) VALUES (?,?,?,?,?,'PASS',35,60)",
                [(f"chr{c}", 100, "A", "G", "0/1") for c in range(1, 23)]
                + [("chr2", *row) for row in rows])
            db.executemany("INSERT INTO meta VALUES (?,?)", [
                ("build", "GRCh37"), ("total_variants", "4000000" if wgs else "40000")])
        raw = self.root / "raw.vcf"
        raw.write_text('##fileformat=VCFv4.2\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="x">\n'
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n" + "".join(
                           f"chr2\t{pos}\t.\tA\tG\t9\t{filt}\t.\tGT:DP\t0/1:{dp}\n"
                           for pos, filt, dp in vcf or [(100, "PASS", 35)]))
        with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
            if bed:
                track = self.root / "coverage.bed"
                track.write_text("".join(f"chr2\t{a}\t{b}\t{dp}\n" for a, b, dp in bed))
                self.assertEqual(build_callable_regions.main(
                    [str(track), "--genome", str(self.path), "--vcf", str(raw)]), 0)
            elif vcf:
                self.assertEqual(estimate_callable_regions.main(
                    [str(raw), "--genome", str(self.path)]), 0)
            self.assertEqual(build_prs_precomputed.main(
                ["--genome", str(self.path), "--prs", str(self.prs)]), 0)

    def read(self):
        """-> {tool: 'supplied' | 'assumed' | 'unknown'} and each tool's own answer."""
        with closing(sqlite3.connect(self.path)) as gn:
            gn.row_factory = sqlite3.Row
            ctx = GenotypeContext()
            trait = determine_genotype(gn, {"id": "t", "snp": SNP}, ctx)
            model = discovery._determine_model_site(gn, SNP, ctx)
            tags = lineage._read_tags(
                gn, {"id": "a", "snps": [{**SNP, "archaic_allele": "alt"}]}, ctx)
            bundle = SimpleNamespace(pos_index={("2", 5000): [PGX]})
            site = pgx.resolve_site(pgx._Ctx(gn, bundle), PGX)
            score = EvidenceCounts(*gn.execute(
                f"SELECT {','.join(EvidenceCounts._fields)} FROM prs_precomputed").fetchone())
        try:
            lookup = variant_lookup._query_variant(None, "2", 5000)
        except NotFound:
            lookup = None

        def reading(supplied, assumed):
            return "supplied" if supplied else "assumed" if assumed else "unknown"

        archaic = tags.decided[0][1] if tags.decided else None
        self.assertFalse(site.genotype and set(site.genotype) != {"A"})
        return {
            "trait": reading(trait.confirmed, trait.assumed),
            "model": reading(model.kind == "confirmed", model.kind == "assumed"),
            "archaic": reading(archaic and archaic.confirmed, archaic and archaic.assumed),
            "pgx": reading(site.call == "supplied_reference", site.call == "assumed_reference"),
            "score": reading(score.supplied_reference, score.assumed),
            "query_variant": reading(lookup and lookup.status == "homozygous_reference", False),
        }, SimpleNamespace(trait=trait, model=model, tags=tags, pgx=site, score=score, lookup=lookup)

    # depth over the site: supplied, estimated from both neighbours, or no track at all
    BED = [(0, 9999, 35)]
    VCF = [(4000, "PASS", 35), (6000, "PASS", 35)]
    DELETION = (4998, "TCAG", "T", "0/1")          # removes 4999-5001

    def test_every_tool_reads_the_same_evidence_the_same_way(self):
        for evidence, options, expected in [
            ("supplied depth", dict(bed=self.BED), SUPPLIED),
            ("supplied depth, small upload", dict(bed=self.BED, wgs=False), SUPPLIED),
            ("estimated depth", dict(vcf=self.VCF), ASSUMED),
            ("no track", {}, ASSUMED),
            # A whole genome is what makes a missing row mean something.
            ("estimated depth, small upload", dict(vcf=self.VCF, wgs=False), SMALL_UPLOAD),
            ("no track, small upload", dict(wgs=False), SMALL_UPLOAD),
            ("too shallow", dict(bed=[(0, 9999, 3)]), UNKNOWN),
            ("outside every interval", dict(bed=[(0, 4000, 35)]), UNKNOWN),
            ("estimated gap", dict(vcf=[(100, "PASS", 35), (4000, "PASS", 35)]), UNKNOWN),
            ("failed call", dict(bed=self.BED, vcf=[(5000, "LowQual", 35)]), UNKNOWN),
            ("failed call, estimated depth",
             dict(vcf=[self.VCF[0], (5000, "LowQual", 35), self.VCF[1]]), UNKNOWN),
            ("deleted, supplied depth", dict(rows=[self.DELETION], bed=self.BED), UNKNOWN),
            ("deleted, estimated depth", dict(rows=[self.DELETION], vcf=self.VCF), UNKNOWN),
            ("deleted, no track", dict(rows=[self.DELETION]), UNKNOWN),
        ]:
            with self.subTest(evidence=evidence):
                self.genome(**options)
                self.assertEqual(self.read()[0], expected)

    def test_which_upstream_calls_remove_the_base(self):
        """A deletion covers the site only with a called ALT that reaches it. The unused
        half of a split record and a deletion that ends earlier leave the base alone."""
        for row, removed in [
            ((4998, "TCAG", "T", "0/1"), True),
            ((4998, "TCAG", "T", "1/1"), True),
            ((4998, "TCAG", "T", "1/0"), True),     # one half of a split 1/2
            ((4997, "GTCA", "G", "1|1"), True),     # the site is the last removed base
            ((4999, "CA", "TG", "0/1"), True),      # replaced together with its neighbour
            ((4500, "T" + "C" * 500, "T", "0/1"), True),
            ((4998, "TCAG", "T", "0/0"), False),
            ((4998, "TCAG", "T", "./."), False),
            ((4997, "GTC", "G", "1/1"), False),     # ends one base before the site
            ((4999, "C", "CAAA", "1/1"), False),    # an insertion next to it
        ]:
            with self.subTest(row=row):
                self.genome([row], bed=self.BED)
                self.assertEqual(self.read()[0], UNKNOWN if removed else SUPPLIED)

    def test_a_deleted_base_names_its_cause(self):
        self.genome([self.DELETION], bed=self.BED)
        _, seen = self.read()
        self.assertEqual((seen.trait.reason, seen.model.reason, seen.tags.first_reason),
                         ("unexpected_allele",) * 3)
        self.assertEqual((seen.pgx.call, seen.pgx.origin), ("unexpected_allele", "deleted"))
        # The population mean replaces the dosage. Nothing failed and depth is not missing.
        self.assertEqual(seen.score, EvidenceCounts(imputed=1))
        self.assertEqual((seen.lookup.status, seen.lookup.variants), ("deleted", []))
        self.assertEqual(seen.lookup.next, ["query_variant(chrom='chr2', pos=4998)"])
        found = variant_lookup._query_variant(None, "chr2", 4998)
        self.assertEqual([(v.ref, v.alt, v.gt) for v in found.variants], [("TCAG", "T", "0/1")])

    def test_an_estimate_is_told_apart_from_no_track(self):
        """Both are assumptions. The caveat must say which one the answer rests on."""
        for options, estimated, origin in ((dict(vcf=self.VCF), True, "estimated"),
                                           ({}, False, "assumed")):
            with self.subTest(origin=origin):
                self.genome(**options)
                _, seen = self.read()
                self.assertEqual((seen.trait.estimated, seen.model.estimated), (estimated,) * 2)
                self.assertEqual(seen.pgx.origin, origin)
                self.assertEqual(seen.score, EvidenceCounts(assumed=1, estimated=int(estimated)))


if __name__ == "__main__":
    unittest.main()
