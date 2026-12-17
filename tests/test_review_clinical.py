"""Regression tests for clinical and pharmacogenomics calls on synthetic genomes."""

import os
import unittest
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch


class ClinicalRegressionTests(unittest.TestCase):
    def setUp(self):
        # Set the paths before importing the MCP server, which may read metadata
        # at import time. Prevent fallback to the most recent local upload.
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.enterContext(patch.dict(os.environ, {
            "GENOSCOPE_USAGE_LOG": "off",
            "GENOME_DB": str(self.root / "no-genome.sqlite"),
            "CLINVAR_DB": str(self.root / "no-clinvar.sqlite"),
        }))
        from tests import test_pharmacogenomics as data

        self.data = data
        self.fixture = data.PgxCase()
        self.fixture.setUp()
        self.addCleanup(self.fixture.tearDown)

    def test_r03_autosomal_ploidy(self):
        """A single allele cannot satisfy either recessive two-copy rule."""
        from tests.test_clinical_variants import build_world, call, g, rec

        catalog = [rec(6, 26093141, 1, "G", "A", gene="HFE:3077"),
                   rec(1, 500, 2, "T", "A", gene="MUTYH:1")]
        controls = [("0/1", "carrier"), ("1/.", "inheritance_not_determined"),
                    ("1/1", "consistent_with_affected"), ("1", "inheritance_not_determined")]
        for i, (gt, token) in enumerate(controls):
            genome = [("chr6", 26093141, "rs1800562", "G", "A", gt),
                      ("chr1", 500, None, "T", "A", gt)]
            paths = build_world(self.root, genome, catalog, [g("HFE"), g("MUTYH")],
                                name=f"case{i}")
            findings = {f.genes[0].symbol: f for f in call(paths).findings}
            self.assertEqual(set(findings), {"HFE", "MUTYH"})
            for gene, f in findings.items():
                with self.subTest(gene=gene, gt=gt):
                    if gt == "1":
                        self.assertEqual(f.zygosity, "haploid")
                    self.assertEqual(f.acmg_reportable, gt == "1/1")
                    self.assertEqual(f.interpretation, token)

    def test_r03_haploid_is_not_a_partner_in_either_direction(self):
        """A second locus with unresolved ploidy cannot promote the first to reportable."""
        from tests.test_clinical_variants import build_world, call, g, rec

        catalog = [rec(1, pos, pos, "T", "A", gene="MUTYH:1") for pos in (500, 510)]
        for i, gt in enumerate(("1", "0/1")):
            genome = [("chr1", 500, None, "T", "A", "0/1"),
                      ("chr1", 510, None, "T", "A", gt)]
            findings = call(build_world(self.root, genome, catalog, [g("MUTYH")],
                                        name=f"pair{i}")).findings
            self.assertEqual(len(findings), 2)
            for f in findings:
                self.assertEqual(f.acmg_reportable, gt == "0/1")
                self.assertEqual(bool(f.same_gene_partners), gt == "0/1")
                self.assertEqual(f.interpretation == "two_variants_phase_unknown", gt == "0/1")

    def test_r03_x_and_mitochondrial_calls_keep_their_own_interpretations(self):
        """Haploid non-PAR X and mitochondrial calls have separate rules."""
        from tests.test_clinical_variants import build_world, call, g, rec

        catalog = [rec("X", 15000000, 1, "G", "A", gene="ABCD1:1"),
                   rec("MT", 150, 2, "G", "A", gene="MT-TEST:2")]
        genome = [("chrX", 15000000, None, "G", "A", "1"),
                  ("chrM", 150, None, "G", "A", "1")]
        paths = build_world(self.root, genome, catalog,
                            [g("ABCD1", "X-linked"), g("MT-TEST", "Mitochondrial")])
        findings = {f.chrom: f for f in call(paths).findings}
        self.assertTrue(findings["chrX"].acmg_reportable)
        self.assertEqual(findings["chrX"].interpretation, "x_linked_hemizygous")
        self.assertEqual(findings["chrM"].interpretation, "mitochondrial_variant")

    def test_clinvar_matches_contig_aliases_without_changing_locus_identity(self):
        """Contig spelling cannot change a location-specific rule or chromosome class."""
        from tests.test_clinical_variants import build_world, call, g, rec

        catalog = [rec(6, 26093141, 1, "G", "A", gene="HFE:3077"),
                   rec("X", 15000000, 2, "G", "A", gene="ABCD1:1"),
                   rec("MT", 150, 3, "G", "A", gene="MT-TEST:2"),
                   rec(6, 26093141, 4, "G", "T", gene="OTHER:3")]
        for i, labels in enumerate([("6", "X", "MT"), ("chr6", "chrX", "M"),
                                    ("CHR6", "x", "chrMT")]):
            with self.subTest(labels=labels):
                genome = [(labels[0], 26093141, "rs1800562", "G", "A", "1/1"),
                          (labels[1], 15000000, None, "G", "A", "1"),
                          (labels[2], 150, None, "G", "A", "1")]
                paths = build_world(self.root, genome, catalog,
                                    [g("HFE"), g("ABCD1", "X-linked"), g("MT-TEST", "Mitochondrial")],
                                    name=f"aliases{i}")
                out = call(paths)
                self.assertEqual(out.total_matches, 3)
                found = {f.chrom: f for f in out.findings}
                self.assertTrue(found["chr6"].acmg_reportable)
                self.assertEqual(found["chrX"].interpretation, "x_linked_hemizygous")
                self.assertEqual(found["chrM"].interpretation, "mitochondrial_variant")

    def test_clinical_conflicts_resolve_only_with_a_clear_winner(self):
        from tests.test_clinical_variants import build_world, call, g, rec

        # Two ClinVar IDs for one allele must not create extra votes or notes.
        catalog = [rec(6, 26093141, vid, "G", "A", gene="HFE:3077") for vid in (1, 2)]
        for i, (other, dp, gq, expected) in enumerate([
                ("0/1", 20, 50, "1/1"), ("0/0", 40, 60, "0/0"),
                ("0/1", 30, 50, None), ("0/0", 30, 50, None),
                ("0/1", 40, 40, None), ("0/1", None, 10, None)]):
            rows = [("6", 26093141, None, "G", "A", "1/1", 30, 50),
                    ("chr6", 26093141, None, "G", "A", other, dp, gq)]
            for j, order in enumerate((rows, rows[::-1])):
                with self.subTest(case=i, order=j):
                    paths = build_world(self.root, order, catalog, [g("HFE")], name=f"dup{i}_{j}")
                    out = call(paths)
                    notes = " ".join(out.notes)
                    self.assertIn("Conflicting calls at 1 catalog site", notes)
                    self.assertEqual(out.total_matches, int(expected == "1/1"))
                    if expected is None:
                        self.assertIn("undetermined", notes)
                        self.assertNotIn("no matching P/LP", notes)
                    else:
                        self.assertIn("genotype quality and read depth", notes)
                        if expected == "1/1":
                            self.assertEqual(out.findings[0].gt, expected)
                            self.assertTrue(out.findings[0].acmg_reportable)
                            self.assertEqual(out.findings[0].clinvar.also_variation_ids, [2])

    def test_acmg_filter_applies_to_conflict_notes(self):
        from tests.test_clinical_variants import build_world, call, g, rec

        rows = [("1", 500, None, "A", "G", gt, 30, 50) for gt in ("0/1", "1/1")]
        catalog = [rec(1, 500, 1, "A", "G", gene="OTHER:1")]
        paths = build_world(self.root, rows, catalog, [g("OTHER")])
        self.assertIn("Conflicting calls at 1 catalog site", " ".join(call(paths).notes))
        filtered = call(paths, acmg_only=True)
        self.assertEqual(filtered.total_matches, 0)
        self.assertNotIn("Conflicting calls", " ".join(filtered.notes))

    def test_three_conflicting_calls_in_every_order(self):
        """Both callers must compare the winner against all three observations."""
        from tests.test_clinical_variants import build_world, call, g, rec

        gene, rsid = "ABCG2", "rs2231142"
        site = self.data.bsite(gene, rsid)
        alt = site["alts37"][0]
        catalog = [rec(site["chrom"], site["pos37"], 1, site["ref37"], alt, gene="ABCG2:1")]
        cases = [
            ("split", ((40, 30), (30, 50), (20, 20))),
            ("winner", ((40, 50), (30, 50), (20, 20))),
            ("tie", ((40, 50), (40, 50), (20, 20))),
            ("missing", ((40, 50), (30, 50), (20, None))),
        ]
        for case, qualities in cases:
            rows = [self.data.row(gene, rsid, gt, dp=dp, gq=gq)
                    for gt, (dp, gq) in zip(("1/1", "0/1", "0/0"), qualities)]
            for i, order in enumerate(permutations(rows)):
                with self.subTest(case=case, order=[r[4] for r in order]):
                    pgx = self.fixture.gene(order, gene=gene)
                    clinical_rows = [(c, p, None, *rest) for c, p, *rest in order]
                    out = call(build_world(self.root, clinical_rows, catalog, [g(gene)],
                                           name=f"{case}_{i}"))
                    if case == "winner":
                        self.assertEqual(pgx.site.genotype, f"{alt}/{alt}")
                        self.assertEqual([f.gt for f in out.findings], ["1/1"])
                    else:
                        self.assertEqual(pgx.site.call, "conflicting")
                        self.assertIsNone(pgx.phenotype)
                        self.assertEqual(out.total_matches, 0)
                        self.assertIn("undetermined", " ".join(out.notes))

    def test_clinical_unresolved_calls_cannot_be_partners_or_leak_hidden_genes(self):
        from tests.test_clinical_variants import build_world, call, g, rec

        records = [rec(1, pos, pos, "G", "A", gene="MUTYH:1") for pos in (500, 510)]
        records += [rec(17, pos, pos, "G", "A", gene="BRCA1:672") for pos in (600, 610)]
        rows = [("chr1", 500, None, "G", "A", "0/1"),
                ("chr1", 510, None, "G", "A", "0/1"),
                ("chr1", 510, None, "G", "A", "1/1"),
                ("chr17", 600, None, "G", "A", "0/1"),
                ("chr17", 600, None, "G", "A", "0/0"),
                ("chr17", 610, None, "G", "A", "0/1"),
                ("chr17", 610, None, "G", "A", "0/0", 20, 40)]
        paths = build_world(self.root, rows, records, [g("MUTYH"), g("BRCA1")])
        out = call(paths, include_sensitive=False)
        self.assertEqual(out.total_matches, 1)
        self.assertFalse(out.findings[0].same_gene_partners)
        self.assertFalse(out.findings[0].acmg_reportable)
        self.assertIn("Conflicting calls at 1 catalog site", " ".join(out.notes))
        self.assertNotIn("genotype quality and read depth", " ".join(out.notes))
        self.assertNotIn("Conflicting calls", " ".join(
            call(paths, gene="BRCA1", include_sensitive=False).notes))
        visible = " ".join(call(paths, gene="BRCA1").notes)
        self.assertIn("undetermined", visible)
        self.assertIn("genotype quality and read depth", visible)

    def test_placeholder_requires_matching_quality_to_be_a_split_sibling(self):
        """A split gVCF reference row must neither erase a variant nor hide a conflict."""
        from tests.test_clinical_variants import build_world, call, g, rec

        gene = "ABCG2"
        site = self.data.bsite(gene, "rs2231142")
        chrom, pos, ref, alt = site["chrom"], site["pos37"], site["ref37"], site["alts37"][0]
        catalog = [rec(chrom, pos, i, ref, alt, gene="ABCG2:1") for i in (1, 2)]
        quality = (30, 50, "PASS")
        for i, (symbol, variant_q, placeholder_q, expected) in enumerate([
                (".", quality, quality, "split"),
                ("<*>", quality, quality, "split"),
                ("<NON_REF>", quality, quality, "split"),
                ("<NON_REF>", quality, (30, 50, "LowQual"), "variant"),
                ("<NON_REF>", quality, (30, 49, "PASS"), "variant"),
                ("<NON_REF>", quality, (31, 50, "PASS"), "reference"),
                ("<NON_REF>", quality, (31, 49, "PASS"), "conflicting"),
                ("<NON_REF>", quality, (None, 50, "PASS"), "conflicting"),
                ("<NON_REF>", (30, None, "PASS"), (30, None, "PASS"), "conflicting"),
                ("<NON_REF>", (30, 50, "."), (30, 50, "."), "conflicting")]):
            rows = [(chrom, pos, ref, alt, "1/1", *variant_q),
                    ("chr" + chrom, pos, ref, symbol, "0|0" if i == 2 else "0/0", *placeholder_q)]
            for j, order in enumerate((rows, rows[::-1])):
                with self.subTest(case=i, order=j):
                    pgx = self.fixture.gene(order, gene=gene, chr_prefix=False)
                    clinical_rows = [(c, p, None, *rest) for c, p, *rest in order]
                    out = call(build_world(self.root, clinical_rows, catalog, [g(gene)],
                                           name=f"split{i}_{j}"))
                    notes = " ".join(out.notes)
                    if expected == "conflicting":
                        self.assertEqual(pgx.site.call, "conflicting")
                        self.assertIsNone(pgx.phenotype)
                        self.assertEqual(out.total_matches, 0)
                        self.assertIn("undetermined", notes)
                        continue
                    base = ref if expected == "reference" else alt
                    self.assertEqual(pgx.site.genotype, f"{base}/{base}")
                    self.assertEqual(pgx.confidence, "high" if expected == "split" else "moderate")
                    self.assertEqual(out.total_matches, int(expected != "reference"))
                    self.assertEqual("Conflicting calls at 1 catalog site" in notes, expected != "split")

    def test_reference_placeholders_do_not_create_catalog_hits_or_mask_real_duplicates(self):
        """Only an actual ALT match can produce a finding. Repeated ALT rows still compete."""
        from tests.test_clinical_variants import build_world, call, g, rec

        records = [rec(1, 100, i, "G", alt) for i, alt in enumerate(("A", "C", "T"), 1)]
        genome = [("1", 100, None, "G", "<NON_REF>", "0/0"),
                  ("1", 100, None, "G", "A", "0/1"),
                  ("1", 100, None, "G", "A", "1/1"),
                  ("1", 100, None, "G", "C", "0/1")]
        out = call(build_world(self.root, genome, records, [g("RECA")]))
        self.assertEqual([f.alt for f in out.findings], ["C"])
        self.assertIn("Conflicting calls at 1 catalog site", " ".join(out.notes))

        gene, site = "CYP2C19", "rs4244285"
        rows = [self.data.row(gene, site, "0/0", alt="<NON_REF>"),
                self.data.row(gene, site, "0/1"), self.data.row(gene, site, "1/1")]
        self.assertEqual(self.fixture.site_of(self.fixture.gene(rows), site).call, "conflicting")

    def test_pgx_conflicting_calls_require_one_pass_row_dominating_every_observation(self):
        gene, site = "CYP2C19", "rs4244285"
        def row(gt, **kwargs):
            return self.data.row(gene, site, gt, **kwargs)

        for other in (row("0/0"), row("1/1", dp=31, gq=49), row("1/1", gq=None),
                      row("1/1", dp=60, filt="LowQual"), row("1/1", dp=2, filt="."),
                      row("1/1", dp="bad")):
            for order in ([row("0/1"), other], [other, row("0/1")]):
                with self.subTest(rows=order):
                    result = self.fixture.gene(order)
                    self.assertEqual(self.fixture.site_of(result, site).call, "conflicting")
                    self.assertIsNone(result.phenotype)
                    self.assertEqual(result.drugs, [])
                    self.assertIn("undetermined", " ".join(result.caveats))
        # A weak third copy, even of the winning genotype, cannot supply missing evidence.
        result = self.fixture.gene([row("1/1"), row("0/0", dp=20), row("1/1", dp=None)])
        self.assertEqual(self.fixture.site_of(result, site).call, "conflicting")

    def test_pgx_winner_can_be_reference_or_variant_but_never_inflates_confidence(self):
        gene, site = "CYP2C19", "rs4244285"
        for gt, genotype, loser in (("0/1", "G/A", {"dp": 20}),
                                    ("1/1", "A/A", {"filt": "LowQual"}),
                                    ("0/0", "G/G", {"gq": 40})):
            winner = self.data.row(gene, site, gt)
            other = self.data.row(gene, site, "1/1" if gt != "1/1" else "0/1", **loser)
            for order in ([winner, other], [other, winner]):
                with self.subTest(rows=order):
                    result = self.fixture.gene(order)
                    self.assertEqual(self.fixture.site_of(result, site).genotype, genotype)
                    self.assertEqual(result.confidence, "moderate")
                    self.assertIn("genotype quality and read depth", " ".join(result.caveats))

    def test_quality_override_applies_only_to_contradictory_genotypes(self):
        """D21 still withholds duplicated ALT copies, even if a caller reports more reads."""
        site = "rs4244285"
        rows = [self.data.row("CYP2C19", site, gt, dp=dp)
                for gt, dp in (("0/1", 30), ("1|0", 40))]
        weaker = self.data.row("CYP2C19", site, "0/0", alt="<NON_REF>", dp=20)
        for records in (rows, rows[::-1], rows + [weaker]):
            result = self.fixture.gene(records)
            self.assertEqual(self.fixture.site_of(result, site).call, "conflicting")
            self.assertIsNone(result.phenotype)

    def test_pgx_bad_quality_does_not_make_reference_confidence_order_dependent(self):
        """A damaged count must not suppress all results or provide strong support."""
        gene, site = "ABCG2", "rs2231142"
        for field in ("dp", "gq"):
            bad = self.data.row(gene, site, "0/0", **{field: "bad"})
            weak = self.data.row(gene, site, "0/0", dp=3)
            for rows in ([bad], [bad, weak], [weak, bad]):
                with self.subTest(field=field, rows=rows):
                    result = self.fixture.gene(rows, gene=gene)
                    self.assertEqual(result.site.call, "measured")
                    self.assertEqual(result.site.quality, "low_confidence")
                    self.assertEqual(result.confidence, "moderate")

    def test_pgx_selected_placeholder_precedes_a_missing_genotype_in_either_order(self):
        """A missing row must not hide another row's unrecognised allele."""
        gene, site = "ABCG2", "rs2231142"
        symbolic = self.data.row(gene, site, "0/1", alt="<NON_REF>")
        missing = self.data.row(gene, site, "./.")
        for rows in ([symbolic, missing], [missing, symbolic]):
            result = self.fixture.gene(rows, gene=gene)
            self.assertEqual(result.site.call, "unexpected_allele")
            self.assertIsNone(result.phenotype)

    def test_sparse_genome_note_respects_direct_measurements(self):
        """A targeted panel can fully cover a single-variant gene."""
        gene = "ABCG2"
        out = self.fixture.call([self.data.row(gene, "rs2231142", "0/0")], gene=gene,
                                wgs=False)
        self.assertEqual(out.genes[0].phenotype, "Normal Function")
        self.assertNotIn("none is called normal", " ".join(out.notes))

    def test_gencc_preserves_modes_with_and_without_mondo(self):
        """A missing disease mapping still contributes gene-level evidence."""
        from build_clinvar import load_gencc
        from tests.test_clinical_variants import g, make_gencc

        tsv = self.root / "gencc.tsv"
        make_gencc(tsv, [g("A"), g("A", "Autosomal dominant", mondo="OMIM:1234")])
        rows, _, covered = load_gencc(tsv, {"A"})
        self.assertEqual(covered, 1)
        self.assertCountEqual(rows, [("A", "MONDO:0000001", "AR", "Definitive"),
                                     ("A", None, "AD", "Definitive")])

    def test_r10_weak_reference(self):
        """One low-quality reference row cannot justify high confidence."""
        for gene, site in (("CYP3A5", "rs776746"), ("DPYD", "rs1801265"),
                           ("CYP2C19", "rs4244285")):
            with self.subTest(gene=gene):
                weak = self.data.row(gene, site, "0/0", dp=1, gq=1)
                strong = self.data.row(gene, site, "0/0")
                self.assertEqual(self.fixture.gene(gene=gene).confidence, "moderate")
                self.assertEqual(self.fixture.gene([strong], gene=gene).confidence, "high")
                result = self.fixture.gene([weak], gene=gene)
                self.assertEqual(self.fixture.site_of(result, site).quality, "low_confidence")
                self.assertEqual(result.confidence, "moderate")

    def test_r10_strong_row_cannot_rescue_weak_reference_at_another_site(self):
        """One reliable row does not resolve a low-quality call at another defining site."""
        gene = "CYP2C19"
        strong = self.data.row(gene, "rs4244285", "0/0")
        weak = self.data.row(gene, "rs3758581", "0/0", gq=1)
        self.assertEqual(self.fixture.gene([strong, weak], gene=gene).confidence, "moderate")

    def test_r01_filtered_pgx(self):
        """A filtered heterozygote must not turn into a measured reference call."""
        import estimate_callable_regions as coverage
        from mcp_server import pgx

        gene = "ABCG2"
        site = self.data.bsite(gene, "rs2231142")
        c, p = site["chrom"], site["pos37"]
        records = [(c, p - 100, "T", "C", "0/1", 30, 50, "PASS"),
                   self.data.row(gene, site["rsid"], "0/1", dp=30, gq=1, filt="LowQual"),
                   (c, p + 100, "T", "C", "0/1", 30, 50, "PASS")]
        # Emulate annotate_vcf.sh's PASS filter in SQLite. The real estimator
        # receives the original three records, just as it does during upload.
        genome = self.fixture.make_genome([r for r in records if r[-1] == "PASS"], wgs=True)
        raw = self.root / "input.vcf"
        header = [
            "##fileformat=VCFv4.2",
            f"##contig=<ID=chr{c}>",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">',
            '##FILTER=<ID=LowQual,Description="Low quality">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample",
        ]
        lines = [f"chr{ch}\t{pos}\t.\t{ref}\t{alt}\t.\t{status}\t.\tGT:DP:GQ\t{gt}:{dp}:{gq}"
                 for ch, pos, ref, alt, gt, dp, gq, status in records]
        raw.write_text("\n".join(header + lines) + "\n", encoding="utf-8")
        self.assertEqual(coverage.main([str(raw), "--genome", genome]), 0)
        result = pgx._pharmacogenomics(gene).genes[0]
        self.assertIsNone(result.site.genotype, f"LowQual 0/1 yielded {result.site}")
        self.assertEqual(result.site.call, "no_call")
        self.assertEqual(result.sites_undetermined, 1)

    def test_r01_interpolated_depth_is_never_a_measurement(self):
        """Only WGS-like genomes may use interpolated coverage for an assumption."""
        import build_callable_regions
        from mcp_server import pgx

        bed = self.root / "depth.bed"
        for gene in ("ABCG2", "CYP3A5", "DPYD"):
            sites = self.data.RAW["genes"][gene]["sites"]
            positions = [s["pos37"] for s in sites]
            bed.write_text(f"{sites[0]['chrom']}\t{min(positions)-1}\t{max(positions)}\t30\n")
            for wgs in (True, False):
                with self.subTest(gene=gene, wgs=wgs):
                    genome = self.fixture.make_genome(wgs=wgs)
                    build_callable_regions.build(bed, genome, estimated=True)
                    result = pgx._pharmacogenomics(gene).genes[0]
                    self.assertEqual(result.sites_measured, 0)
                    if wgs:
                        self.assertEqual(result.sites_assumed, result.sites_total)
                        self.assertEqual(result.confidence, "moderate")
                        self.assertIn("estimated coverage", " ".join(result.caveats))
                        self.assertNotIn("no coverage track", " ".join(result.caveats))
                    else:
                        self.assertEqual(result.sites_undetermined, result.sites_total)
                        self.assertEqual(result.confidence, "not_determined")

    def test_r16_symbolic_alt(self):
        """A genotype selecting a symbolic alternate has an unknown allele."""
        gene, site = "ABCG2", "rs2231142"
        ref = self.data.bsite(gene, site)["ref37"]
        for alt in (".", "<NON_REF>", "<*>"):
            control = self.data.row(gene, site, "0/0", alt=alt)
            known = self.fixture.gene([control], gene=gene, wgs=False)
            self.assertEqual(known.site.genotype, f"{ref}/{ref}")
            self.assertEqual(known.site.call, "measured")
            for gt in ("0/1", "1|0", "1/1"):
                with self.subTest(alt=alt, gt=gt):
                    record = self.data.row(gene, site, gt, alt=alt)
                    result = self.fixture.gene([record], gene=gene)
                    self.assertIsNone(result.site.genotype)
                    self.assertEqual(result.site.call, "unexpected_allele")
                    self.assertEqual(result.sites_undetermined, 1)
                    self.assertIsNone(result.phenotype)


if __name__ == "__main__":
    unittest.main(verbosity=2)
