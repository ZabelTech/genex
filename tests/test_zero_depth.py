"""Zero depth cannot create inferred pharmacogenomic reference calls."""

from pathlib import Path

import build_callable_regions
from tests import test_pharmacogenomics as pgx


class ZeroDepthPgxTests(pgx.PgxCase):
    def test_zero_depth_import_cannot_turn_unmeasured_tpmt_into_reference(self):
        genome = self.make_genome(wgs=False)
        bed = Path(genome).with_suffix(".bed")
        sites = pgx.RAW["genes"]["TPMT"]["sites"]

        def upload_track(tail):
            bed.write_text("".join(f"{s['chrom']}\t{s['pos37'] - 1}\t{s['pos37']}\t{tail}\n"
                                   for s in sites))
            return build_callable_regions.build(str(bed), genome)

        def result():
            gene, = self.call_mcp({"gene": "TPMT"})["genes"]
            return gene["sites_measured"], gene.get("phenotype"), gene["confidence"]

        self.assertEqual(upload_track("0"), 45)
        self.assertEqual(result()[:2], (0, None))
        with self.assertRaisesRegex(ValueError, "callable interval has zero depth"):
            upload_track("callable\t0")
        self.assertEqual(result()[:2], (0, None))
        self.assertEqual(upload_track("callable\t30"), 45)
        self.assertEqual(result(), (45, "Normal Metabolizer", "moderate"))
