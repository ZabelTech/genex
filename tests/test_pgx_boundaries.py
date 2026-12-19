"""Public PGx checks for synthetic genomes against the tracked panel."""

from mcp_server import pgx
from tests.test_pharmacogenomics import HAPB3, INTRONIC, PgxCase, row


class PanelTests(PgxCase):
    def test_partial_genome_panel_and_drill_down_agree(self):
        # The panel may omit quiet sites, but drilling down must give the same
        # candidates, guidance, confidence, counts, caveats and next calls.
        rows = [row("CYP2C19", "rs4244285", "0/1"),
                row("SLCO1B1", "rs4149056", "0/1"),
                row("DPYD", "rs75017182", "./."), row("DPYD", "rs56038477", "0/1"),
                row("ABCG2", "rs2231142", "0|1")]
        panel = self.call(rows, wgs=False)
        self.assertEqual([g.gene for g in panel.genes], list(pgx.SUPPORTED_GENES))
        self.assertEqual([g.gene for g in panel.not_callable], list(pgx.NOT_CALLABLE))
        for summary in panel.genes:
            with self.subTest(gene=summary.gene):
                detail, = pgx._pharmacogenomics(summary.gene).genes
                self.assertEqual(summary.model_dump(exclude={"sites"}),
                                 detail.model_dump(exclude={"sites"}))
                self.assertEqual(summary.sites, [s for s in detail.sites
                                                 if s.inverted or s.call != "not_covered"])
                self.assertEqual(summary.sites_assumed, 0)
        self.assertEqual(panel.next, [f'pharmacogenomics(gene="{name}")'
                                      for name in pgx.SUPPORTED_GENES[:5]])

    def test_known_unsupported_genes_never_get_a_partial_call(self):
        self.make_genome()
        for gene, reason in pgx.NOT_CALLABLE.items():
            with self.subTest(gene=gene):
                result = self.call_mcp({"gene": f" {gene.lower()} "})
                self.assertEqual(result["genes"], [])
                self.assertEqual(result["not_callable"], [{"gene": gene, "reason": reason}])

    def test_bundle_errors_are_local_and_preserve_order(self):
        def corrupt(data):
            genes = data["genes"]
            genes["CYP2C19"]["sites"][0]["pos37"] = True
            genes["CYP2C9"]["alleles"]["*1"].pop("activity")
            genes["DPYD"]["alleles"]["Reference"]["defs"].clear()
            genes["ABCG2"]["drugs"][0]["recommendation"] = {"x": {"adult": False}}

        self.local_bundle(corrupt)
        panel = self.call()
        dropped = pgx.load_bundle().dropped
        self.assertEqual(list(dropped), ["ABCG2", "CYP2C19", "CYP2C9", "DPYD"])
        self.assertEqual([g.gene for g in panel.genes],
                         [g for g in pgx.SUPPORTED_GENES if g not in dropped])
        for name, reason in dropped.items():
            with self.subTest(gene=name):
                result = self.call_mcp({"gene": name})
                self.assertEqual(result["error_type"], "not_available")
                self.assertIn(f"gene {name} failed validation: {reason}", result["message"])
                self.assertIn(f"gene {name} was dropped from the bundle as malformed "
                              f"({reason}); the other genes are shown", panel.notes)


class MixedCallTests(PgxCase):
    def test_missing_and_selected_placeholder_are_order_independent(self):
        # A selected placeholder outranks a missing diploid call in either order.
        missing = row("ABCG2", "rs2231142", "0/.")
        selected = row("ABCG2", "rs2231142", "0/1", alt="<NON_REF>")
        for rows in ([missing, selected], [selected, missing]):
            g = self.gene(rows, gene="ABCG2")
            self.assertEqual(g.site.call, "unexpected_allele")
            self.assertIsNone(g.site.genotype)
            self.assertEqual((g.confidence, g.drugs), ("not_determined", []))

    def test_hapb3_extra_copy_and_partial_evidence(self):
        # A measured intronic genotype decides the count even when the exonic
        # proxy has more or fewer variant copies. Do not double-count the pair.
        for gt1, gt2, allele, score, excess in (
                ("0/1", "1/1", HAPB3, "1.5", True),
                ("1/1", "0/1", INTRONIC, "1.0", False),
                ("1/1", "./.", INTRONIC, "1.0", False)):
            with self.subTest(intronic=gt1, exonic=gt2):
                g = self.gene([row("DPYD", "rs75017182", gt1),
                               row("DPYD", "rs56038477", gt2)], gene="DPYD")
                self.assertEqual([v.allele for v in g.variants_found], [allele])
                self.assertEqual(g.activity_score, score)
                self.assertEqual(any("extra copy" in s for s in g.caveats), excess)
