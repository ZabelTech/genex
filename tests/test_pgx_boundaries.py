"""Public PGx checks for synthetic genomes against the tracked panel."""

import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch

import build_pgx_data as builder
from mcp_server import pgx
from tests import test_pharmacogenomics as fixtures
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


class BundleValidationTests(PgxCase):
    def test_invalid_reference_drops_only_its_gene_through_the_tool(self):
        self.make_genome()
        expected = [g for g in self.call_mcp({})["genes"] if g["gene"] != "CYP2C19"]
        for ref in ([], {}, 0, None, "unknown"):
            with self.subTest(reference=ref):
                self.local_bundle(lambda b, ref=ref: b["genes"]["CYP2C19"].update(
                    reference_allele=ref))
                panel = self.call_mcp({})
                self.assertIn("genes", panel)
                self.assertEqual(panel["genes"], expected)
                self.assertIn("gene CYP2C19 was dropped from the bundle as malformed "
                              "(reference allele missing); the other genes are shown",
                              panel["notes"])
                error = self.call_mcp({"gene": "CYP2C19"})
                self.assertEqual(error["error_type"], "not_available")
                self.assertIn("gene CYP2C19 failed validation: reference allele missing",
                              error["message"])

    def test_one_bad_field_preserves_the_specific_gene_rejection(self):
        gene = fixtures.RAW["genes"]["CYP2C19"]
        site = gene["sites"][0]
        sid, drug = site["id"], gene["drugs"][0]["drug"]
        cases = [
            ((), [], "gene entry is not an object"),
            (("kind",), [], "bad kind"),
            (("lookup",), {}, "bad lookup"),
            (("sites",), [], "no sites"),
            (("sites",), [site, site], "duplicate site id"),
            (("sites", 0), None, "site is not an object"),
            (("sites", 0, "grch38"), {"ref": "N"}, f"site {sid} has no GRCh38 reference base"),
            (("sites", 0, "alts37"), [[]], f"site {sid} has bad alts37"),
            (("sites", 0, "id"), [], "site [] id does not match chrom:pos37:ref37"),
            (("sites", 0, "min"), {}, f"site {sid} has bad min forms"),
            (("alleles",), {}, "no alleles"),
            (("alleles", "*2", "defs"), [], "allele *2 has no defs"),
            (("alleles", "*2", "score_dense"), 1, "allele *2 has a non-boolean score_dense"),
            (("alleles", "*2", "label"), 7, "allele *2 has a non-string label"),
            (("alleles", "*2", "defs"), {"bad": "G"}, "allele *2 names unknown site bad"),
            (("alleles", "*2", "defs"), {sid: "N"}, f"allele *2 has an invalid allele string at {sid}"),
            (("phenotypes",), [], "no phenotypes lookup"),
            (("phenotype_gaps",), [1], "bad phenotype_gaps"),
            (("phenotypes",), {}, "phenotypes lookup lacks Decreased function / Decreased function"),
            (("drugs", 0, "level"), [], "bad drugs list"),
            (("drugs", 0, "other_genes"), [False], f"drug {drug} has a bad other_genes list"),
            (("kind",), "single_variant", "single-variant gene must have one site and two alleles"),
        ]
        for path, value, reason in cases:
            with self.subTest(field=path, reason=reason):
                def corrupt(data, path=path, value=value):
                    parent = data["genes"]
                    keys = ("CYP2C19", *path)
                    for key in keys[:-1]:
                        parent = parent[key]
                    parent[keys[-1]] = value

                self.local_bundle(corrupt)
                self.assertEqual(pgx.load_bundle().dropped, {"CYP2C19": reason})

    def test_unusable_panels_fail_at_load(self):
        for fields, reason in [
            ({"schema_version": True}, "no integer schema_version"),
            ({"genes": {}}, "has no genes"),
            ({"genes": {"CYP2C19": None}}, "no gene in pgx_panel.json passed validation"),
        ]:
            with self.subTest(reason=reason):
                self.local_bundle(lambda b, fields=fields: b.update(fields))
                with self.assertRaisesRegex(pgx.PgxBundleUnavailable, reason):
                    pgx.load_bundle()
        invalid = Path(self.tmpdir()) / "invalid.json"
        invalid.write_bytes(b"\xff")
        with self.assertRaisesRegex(pgx.PgxBundleUnavailable, "could not be read"):
            pgx.load_bundle(str(invalid))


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


class BuilderTests(unittest.TestCase):
    def test_positions_keep_flags_and_take_the_last_gene(self):
        # A VCF flag must not be mistaken for the panel symbol, and other
        # attributes can have values containing '='.
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "positions.vcf"
            path.write_text("##header\nchr2\t100\t.\ta\tc,t\t.\t.\tPX=X;flag;A=b=c;PX=DPYD\n")
            header, rows = builder.read_positions(str(path))
        self.assertEqual(header, ["##header"])
        self.assertEqual(rows, [{"chrom": "chr2", "pos": 100, "id": None, "ref": "A",
                                 "alts": ["C", "T"], "gene": "DPYD"}])

    def test_cached_cpic_data_round_trips_into_a_readable_panel(self):
        # Exercise the external JSON boundary without network access, including
        # skipped definitions, null phenotypes and retained upstream fields.
        cpic, rows = fixtures.BuildScriptTests()._mini_cpic()
        cpic["release"] = {"tag_name": "v1", "release_info": 7}
        cpic["gene"][0]["extra"] = "untouched"
        values = [cpic[k] for k in ("gene", "definitions", "alleles", "gene_results",
                                    "pairs", "recommendations", "release")]
        opener = Mock(side_effect=[io.BytesIO(json.dumps(v).encode()) for v in values])
        with tempfile.TemporaryDirectory() as tmp:
            fetch = builder.Fetcher(tmp, min_interval=0, opener=opener)
            self.assertEqual(builder.fetch_cpic(fetch), cpic)
            cached = builder.fetch_cpic(fetch)
            self.assertEqual(fetch.network_calls, 7)
            gene, stats = builder.assemble_gene("CYP3A5", cached, rows,
                                               lambda c, p, n: ("7", p + 1000),
                                               lambda c, p, n: "C", "3.4.0", lambda s: None)
            self.assertEqual(stats["skew"], 1)
            path = Path(tmp) / "panel.json"
            builder.write_bundle({"schema_version": 1, "genes": {"CYP3A5": gene},
                                  "provenance": {}}, str(path))
            parsed = pgx.load_bundle(str(path)).genes["CYP3A5"]
        self.assertEqual(parsed.alleles, ["*1", "*3"])
        self.assertIsNone(parsed.phenotypes["No function / Normal function"])
        self.assertEqual(parsed.dense, {"*1": [frozenset("C")], "*3": [frozenset("T")]})

    def test_bad_upstream_shapes_keep_the_source_name(self):
        for index, message in [(1, "CPIC definitions response is not a list"),
                               (6, "latest release has no tag_name")]:
            with self.subTest(message=message):
                values = [[] for _ in range(6)] + [{"tag_name": "v1"}]
                values[index] = {}
                fetch = Mock()
                fetch.json.side_effect = values
                with self.assertRaisesRegex(builder.BuildError, message):
                    builder.fetch_cpic(fetch)

    def test_local_liftover_matches_the_coordinate_adapter(self):
        # The dependency returns None for an unknown chromosome and an empty
        # list for an alignment gap. The builder requires exactly one match.
        from pyliftover import LiftOver

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "synthetic.chain"
            path.write_text("chain 9 chr1 1000 + 100 110 chr2 1000 + 200 210 1\n10\n\n"
                            "chain 3 chr1 1000 + 105 110 chr3 1000 + 300 305 2\n5\n")
            convert = LiftOver(str(path)).convert_coordinate
            self.assertIsNone(convert("unknown", 101))
            self.assertEqual(convert("chr1", 110), [])
            self.assertEqual(convert("chr1", 100), [("chr2", 200, "+", 9)])
            self.assertEqual(convert("chr1", 100, "-"), [("chr2", 200, "-", 9)])
            self.assertEqual(convert("chr1", 105), [("chr2", 205, "+", 9), ("chr3", 300, "+", 3)])
            self.assertEqual(builder.lift_record(convert, "chr1", 101, 5), ("2", 201))
            with self.assertRaisesRegex(builder.BuildError, "contiguously"):
                builder.lift_record(convert, "chr1", 101, 6)

    def test_unrelated_or_unused_source_fields_do_not_block_a_supported_gene(self):
        # The recommendation feed spans other drugs and genes. Its unused
        # fields, and a skipped allele's metadata, are outside this build.
        cpic, rows = fixtures.BuildScriptTests()._mini_cpic()
        cpic["release"] = {"tag_name": "v1"}
        cpic["gene"].extend([{"symbol": "unknown", "notesondiplotype": 1}, None])
        cpic["definitions"].append({"genesymbol": "unknown", "allele_location_value": 1})
        cpic["alleles"].append({"genesymbol": "CYP3A5", "name": "*4",
                                "frequency": "unused", "clinicalfunctionalstatus": 3})
        cpic["gene_results"].append({"genesymbol": "unknown", "gene_result_lookup": 2})
        cpic["pairs"] = [{"genesymbol": "CYP3A5", "cpiclevel": "C"},
                         {"genesymbol": "CYP3A5", "drugname": "x", "cpiclevel": "A"}]
        cpic["recommendations"] = [{"drugname": "unused", "lookupkey": 1},
                                   {"drugname": "x", "lookupkey": {"other": 1},
                                    "classification": []},
                                   {"drugname": "x", "lookupkey": {"CYP3A5": "Normal"},
                                    "classification": "Strong"}]
        fetch = Mock()
        fetch.json.side_effect = [cpic[k] for k in ("gene", "definitions", "alleles",
                                                     "gene_results", "pairs", "recommendations",
                                                     "release")]
        loaded = builder.fetch_cpic(fetch)
        entry, _ = builder.assemble_gene("CYP3A5", loaded, rows, lambda c, p, n: ("7", p),
                                         lambda c, p, n: "C", "3.4.0", lambda s: None)
        self.assertEqual(list(entry["alleles"]), ["*1", "*3"])
        drug, = entry["drugs"]
        self.assertEqual(drug["classification"], {"Normal": {"general": "Strong"}})

    def test_batch_selects_requested_regions_before_checking_completeness(self):
        fetch = Mock()
        fetch.get.return_value = json.dumps([
            {"id": "unrelated", "seq": 7},
            {"id": "chromosome:GRCh37:1:101:102:1", "seq": "ac"},
        ]).encode()
        key = ("1", 101, 102)
        self.assertEqual(builder.ensembl_sequences(fetch, [key, key]), {key: "AC"})
        self.assertEqual(json.loads(fetch.get.call_args.kwargs["data"]),
                         {"regions": ["1:101..102:1"]})
        with self.assertRaisesRegex(builder.BuildError, "returned no sequence"):
            builder.ensembl_sequences(fetch, [key, ("1", 104, 104)])

    def test_retry_exhaustion_cannot_publish_a_partial_download(self):
        opener = Mock(side_effect=TimeoutError("timeout"))
        with tempfile.TemporaryDirectory() as tmp, patch.object(builder.time, "sleep"):
            fetch = builder.Fetcher(tmp, min_interval=0, opener=opener)
            with self.assertRaisesRegex(builder.BuildError, "network error fetching"):
                fetch.get("https://example.invalid", "data")
            self.assertEqual(fetch.network_calls, 4)
            self.assertEqual(list(Path(fetch.cache).iterdir()), [])
