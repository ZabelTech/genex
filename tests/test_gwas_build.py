"""Hermetic tests for build_gwas.py (claim-evidence spec §1.2, §12).

Synthetic associations / studies / efo-map files only: this machine holds no GWAS
Catalog download, and the real build is a deploy-time step. The associations fixture
carries the real 38-column header in the real order (research §2), so a column renamed
in the file would be caught here rather than at build time.

What these tests protect: the mirror's whole claim is "at least two publications, at
least one of them not UK Biobank only, at p strictly below 5e-8". Each test below pins
one half of that sentence, because every one of them is a way to overstate the evidence
behind an insight.
"""

from __future__ import annotations

import os
import shutil
import sqlite3
import tempfile
import unittest
import zipfile

import build_gwas

# research §2: the file's own column names, in the file's own order.
HEADER = ["DATE ADDED TO CATALOG", "PUBMEDID", "FIRST AUTHOR", "DATE", "JOURNAL", "LINK",
          "STUDY", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE", "REPLICATION SAMPLE SIZE",
          "REGION", "CHR_ID", "CHR_POS", "REPORTED GENE(S)", "MAPPED_GENE",
          "UPSTREAM_GENE_ID", "DOWNSTREAM_GENE_ID", "SNP_GENE_IDS",
          "UPSTREAM_GENE_DISTANCE", "DOWNSTREAM_GENE_DISTANCE",
          "STRONGEST SNP-RISK ALLELE", "SNPS", "MERGED", "SNP_ID_CURRENT", "CONTEXT",
          "INTERGENIC", "RISK ALLELE FREQUENCY", "P-VALUE", "PVALUE_MLOG",
          "P-VALUE (TEXT)", "OR or BETA", "95% CI (TEXT)", "PLATFORM [SNPS PASSING QC]",
          "CNV", "MAPPED_TRAIT", "MAPPED_TRAIT_URI", "STUDY ACCESSION",
          "GENOTYPING TECHNOLOGY"]

OBO = "http://purl.obolibrary.org/obo/"
EFO = "http://www.ebi.ac.uk/efo/"


def row(pmid, snps, mlog, p, uri, acc, *, cur="", mapped="", trait="a trait"):
    r = [""] * len(HEADER)
    at = lambda name, v: r.__setitem__(HEADER.index(name), v)  # noqa: E731
    at("PUBMEDID", pmid)
    at("SNPS", snps)
    at("SNP_ID_CURRENT", cur)
    at("PVALUE_MLOG", str(mlog))
    at("P-VALUE", p)
    at("MAPPED_TRAIT", mapped)
    at("MAPPED_TRAIT_URI", uri)
    at("STUDY ACCESSION", acc)
    at("DISEASE/TRAIT", trait)
    return r


def _tsv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        for r in [header, *rows]:
            fh.write("\t".join(r) + "\n")


def _zip(path, header, rows, *, date=(2026, 12, 8, 0, 0, 0), member="assoc.tsv"):
    body = "".join("\t".join(r) + "\n" for r in [header, *rows])
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(zipfile.ZipInfo(member, date_time=date), body)


class _Case(unittest.TestCase):
    """Writes the three inputs, runs the build, reads the mirror back."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        self.out = os.path.join(self.tmp, "gwas.db")
        self.log: list[str] = []

    def write(self, rows, *, studies=(("GCST1", "UKB"),), efo=(), header=None,
              zipped=True, zip_date=(2026, 12, 8, 0, 0, 0)):
        self.assoc = os.path.join(self.tmp, "assoc." + ("zip" if zipped else "tsv"))
        hdr = HEADER if header is None else header
        (_zip if zipped else _tsv)(self.assoc, hdr, rows, **(
            {"date": zip_date} if zipped else {}))
        self.studies = os.path.join(self.tmp, "studies.tsv")
        _tsv(self.studies, ["STUDY ACCESSION", "COHORT", "STUDY"],
             [[a, c, "s"] for a, c in studies])
        self.efo = os.path.join(self.tmp, "efo.tsv")
        _tsv(self.efo, ["Disease trait", "EFO term", "EFO URI", "Parent term"],
             [["d", term, uri, "p"] for uri, term in efo])
        return self.assoc, self.studies, self.efo

    def build(self, **kw):
        kw.setdefault("release", "2026-12-08")
        return build_gwas.build_mirror(self.assoc, self.studies, self.efo, self.out,
                                       log=self.log.append, **kw)

    def pairs(self):
        with sqlite3.connect(self.out) as c:
            c.row_factory = sqlite3.Row
            return {(r["rsid"], r["efo_id"]): dict(r)
                    for r in c.execute("SELECT * FROM gwas_assoc")}

    def meta(self):
        with sqlite3.connect(self.out) as c:
            return dict(c.execute("SELECT key,value FROM gwas_meta"))

    def aliases(self):
        with sqlite3.connect(self.out) as c:
            return dict(c.execute("SELECT alias,rsid FROM gwas_rsid_alias"))


# ─── rule R2: how many publications, and whose cohorts ───────────────────────
class ReplicationRuleTests(_Case):
    def test_two_pmids_one_non_ukb_is_stored(self):
        """The claim "replicated" rests on two publications that are not both the same
        biobank. This is the one shape that earns a stored row."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "MONDO_1", "GCST_UKB"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "MONDO_1", "GCST_OTHER")],
                   studies=(("GCST_UKB", "UKB"), ("GCST_OTHER", "FinnGen")))
        c = self.build()
        self.assertEqual(c["pairs"], 1)
        p = self.pairs()[("rs1", "MONDO_1")]
        self.assertEqual((p["n_pmids"], p["best_p"]), (2, "1E-9"))
        self.assertAlmostEqual(p["best_mlog"], 9.0)

    def test_both_pmids_ukb_only_is_not_stored(self):
        """Two reports from the same biobank are not two samples (research §3: 36% of
        R1 pairs are UK Biobank only). Dropping them is the whole point of R2."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "MONDO_1", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "MONDO_1", "GCST_B")],
                   studies=(("GCST_A", "UKB"), ("GCST_B", "AoU|UKBB")))
        with self.assertRaises(build_gwas.BuildError):
            self.build()
        self.assertFalse(os.path.exists(self.out))

    def test_single_pmid_is_not_stored(self):
        """One report is not a replication, however small its p-value (D11)."""
        self.write([row("1", "rs1", 300.0, "1E-300", OBO + "MONDO_1", "GCST_X"),
                    row("1", "rs1", 9.0, "1E-9", OBO + "MONDO_1", "GCST_Y"),
                    row("3", "rs9", 9.0, "1E-9", OBO + "MONDO_1", "GCST_X"),
                    row("4", "rs9", 9.0, "1E-9", OBO + "MONDO_1", "GCST_X")],
                   studies=(("GCST_X", "FinnGen"), ("GCST_Y", "FinnGen")))
        self.build()
        self.assertEqual(list(self.pairs()), [("rs9", "MONDO_1")])

    def test_ukb_is_read_per_pair_not_per_publication(self):
        """D18, the reading that decides thousands of pairs: PMID 2 ran a UK Biobank
        study for trait B, and a FinnGen study for trait A. For trait A it is therefore
        non-UKB support, so (rs1, A) IS replicated. Under the all-studies reading PMID 2
        would be UKB everywhere and (rs1, A) would be dropped."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_UKB"),
                    row("2", "rs1", 8.5, "1E-8", OBO + "A", "GCST_FIN"),
                    row("2", "rs1", 8.5, "1E-8", OBO + "B", "GCST_UKB"),
                    row("1", "rs1", 9.0, "1E-9", OBO + "B", "GCST_UKB")],
                   studies=(("GCST_UKB", "UKB"), ("GCST_FIN", "FinnGen")))
        self.build()
        # (rs1, A): PMID 2 supports it only through its FinnGen row -> stored.
        # (rs1, B): both PMIDs support it only through UK Biobank rows -> dropped.
        self.assertEqual(sorted(self.pairs()), [("rs1", "A")])

    def test_a_ukb_row_on_this_pair_makes_that_pmid_ukb_for_this_pair(self):
        """The other half of the same reading: a PMID that has ANY UK Biobank row for
        THIS pair is UKB support for this pair, even when it also has a non-UKB row for
        another trait. Both PMIDs here are UKB for (rs1, A), so nothing is stored."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_UKB"),
                    row("1", "rs1", 8.0, "1E-8", OBO + "A", "GCST_FIN"),
                    row("2", "rs1", 8.5, "1E-8", OBO + "A", "GCST_UKB"),
                    row("2", "rs1", 8.5, "1E-8", OBO + "B", "GCST_FIN")],
                   studies=(("GCST_UKB", "UKB"), ("GCST_FIN", "FinnGen")))
        with self.assertRaises(build_gwas.BuildError):
            self.build()

    def test_study_absent_from_the_studies_file_counts_as_non_ukb(self):
        """Fail open on the cohort question, and SAY SO in the report: an unknown study
        is not silently assumed to be UK Biobank."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_UKB"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_UNLISTED")],
                   studies=(("GCST_UKB", "UKB"),))
        c = self.build()
        self.assertEqual(c["pairs"], 1)
        self.assertEqual(c["studies_missing_from_studies_file"], 1)
        self.assertTrue(any("missing from the studies file" in m for m in self.log))


# ─── the p-value predicate ───────────────────────────────────────────────────
class PValueTests(_Case):
    def _two(self, mlog, p):
        return [row("1", "rs1", mlog, p, OBO + "A", "GCST_A"),
                row("2", "rs1", mlog, p, OBO + "A", "GCST_B")]

    def test_exactly_5e8_is_excluded_and_4_9e8_is_kept(self):
        """`p < 5e-8` is strict. The 9,085 rows that read `5E-8` carry PVALUE_MLOG
        7.30103 exactly; admitting them would silently change the replication counts
        (61,266 R1 pairs instead of 60,644, research §3)."""
        self.write(self._two(7.30103, "5E-8"), studies=(("GCST_A", "FinnGen"),))
        with self.assertRaises(build_gwas.BuildError):
            self.build()
        self.write(self._two(7.3098, "4.9E-8"), studies=(("GCST_A", "FinnGen"),))
        self.assertEqual(self.build()["pairs"], 1)

    def test_pvalue_mlog_is_used_so_1e5698_does_not_underflow(self):
        """float('1E-5698') is 0.0, which would read as "not significant". The mirror
        must use PVALUE_MLOG and keep the P-VALUE text verbatim."""
        self.write(self._two(5698.0, "1E-5698"), studies=(("GCST_A", "FinnGen"),))
        self.build()
        p = self.pairs()[("rs1", "A")]
        self.assertEqual(p["best_p"], "1E-5698")
        self.assertAlmostEqual(p["best_mlog"], 5698.0)

    def test_unparsable_pvalue_mlog_is_skipped_and_counted(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A"),
                    row("3", "rs1", "", "1E-9", OBO + "A", "GCST_A"),
                    row("4", "rs1", "NA", "1E-9", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        c = self.build()
        self.assertEqual(c["rows_bad_pvalue"], 2)
        self.assertEqual(self.pairs()[("rs1", "A")]["n_pmids"], 2)

    def test_best_p_text_comes_from_the_most_significant_row(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1", 45.1549, "7E-45", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual(self.pairs()[("rs1", "A")]["best_p"], "7E-45")


# ─── which rows describe one of the person's variants ────────────────────────
class RowShapeTests(_Case):
    def test_non_single_rsid_rows_are_dropped(self):
        """chr:pos rows have no rsID to join on; ` x ` interaction and `; ` haplotype
        rows are not a statement about one variant. 203,552 + 3,288 + 1,956 rows
        (research §2) must not become evidence for anything."""
        self.write([row("1", "chr14:89741552", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1 x rs2", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("3", "rs1; rs2", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("4", "rs1, rs2", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("5", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("6", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        c = self.build()
        self.assertEqual(c["rows_not_single_rsid"], 4)
        self.assertEqual(self.pairs()[("rs1", "A")]["n_pmids"], 2)

    def test_a_row_with_two_uris_counts_for_both_traits(self):
        self.write([row("1", "rs1", 9.0, "1E-9", f"{OBO}A,{EFO}EFO_2", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", f"{OBO}A,{EFO}EFO_2", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual(sorted(self.pairs()), [("rs1", "A"), ("rs1", "EFO_2")])

    def test_a_row_with_no_uri_is_skipped_and_counted(self):
        self.write([row("1", "rs1", 9.0, "1E-9", "", "GCST_A"),
                    row("2", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("3", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        c = self.build()
        self.assertEqual(c["rows_no_uri"], 1)


# ─── trait labels ────────────────────────────────────────────────────────────
class TraitLabelTests(_Case):
    def _pair(self, uri, mapped):
        return [row("1", "rs1", 9.0, "1E-9", uri, "GCST_A", mapped=mapped),
                row("2", "rs1", 8.0, "1E-8", uri, "GCST_A", mapped=mapped)]

    def test_label_comes_from_the_efo_mapping_file(self):
        """The ontology label WINS over the row's own MAPPED_TRAIT, which is free text a
        curator typed per study: the same EFO id must read the same way on every insight.
        The two strings differ here on purpose; with one string this test would also pass
        if the mapping file were never consulted."""
        self.write(self._pair(OBO + "MONDO_0005148", "T2D (study wording)"),
                   studies=(("GCST_A", "FinnGen"),),
                   efo=((OBO + "MONDO_0005148", "type 2 diabetes mellitus"),))
        self.build()
        self.assertEqual(self.pairs()[("rs1", "MONDO_0005148")]["trait"],
                         "type 2 diabetes mellitus")

    def test_single_uri_missing_from_the_map_falls_back_to_mapped_trait(self):
        """1,951 URIs used by significant rows are absent from the mapping file
        (research §2). With one URI on the row, MAPPED_TRAIT is unambiguous."""
        self.write(self._pair(OBO + "OBA_1", "some measurement"),
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual(self.pairs()[("rs1", "OBA_1")]["trait"], "some measurement")

    def test_several_uris_missing_from_the_map_fall_back_to_the_bare_id(self):
        """MAPPED_TRAIT is a comma-joined list whose labels may themselves contain
        commas, so it cannot be split: with several URIs the id is the honest label."""
        self.write([row("1", "rs1", 9.0, "1E-9", f"{OBO}X_1,{OBO}X_2", "GCST_A",
                        mapped="1,5 anhydroglucitol measurement, other thing"),
                    row("2", "rs1", 8.0, "1E-8", f"{OBO}X_1,{OBO}X_2", "GCST_A",
                        mapped="1,5 anhydroglucitol measurement, other thing")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual({k[1]: v["trait"] for k, v in self.pairs().items()},
                         {"X_1": "X_1", "X_2": "X_2"})

    def test_a_pair_keeps_the_label_of_its_best_row(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "X_1", "GCST_A", mapped="best"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "X_1", "GCST_A", mapped="worse")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual(self.pairs()[("rs1", "X_1")]["trait"], "best")


# ─── dbSNP merges ────────────────────────────────────────────────────────────
class AliasTests(_Case):
    def test_snp_id_current_becomes_an_alias_for_the_reported_rsid(self):
        """10,694 rows report an rsID that dbSNP has since merged (research §2). Either
        id must find the pair, so the merged id is stored pointing AT the stored rsID."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A", cur="777"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A", cur="777")],
                   studies=(("GCST_A", "FinnGen"),))
        c = self.build()
        self.assertEqual(self.aliases(), {"rs777": "rs1"})
        self.assertEqual(c["aliases"], 1)

    def test_same_rsid_in_snp_id_current_is_not_an_alias(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A", cur="1"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A", cur="1")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual(self.aliases(), {})

    def test_an_alias_claimed_by_two_stored_rsids_is_dropped_and_counted(self):
        """An ambiguous alias would attach another variant's associations to this one."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A", cur="777"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A", cur="777"),
                    row("1", "rs2", 9.0, "1E-9", OBO + "A", "GCST_A", cur="777"),
                    row("2", "rs2", 8.0, "1E-8", OBO + "A", "GCST_A", cur="777")],
                   studies=(("GCST_A", "FinnGen"),))
        c = self.build()
        self.assertEqual(self.aliases(), {})
        self.assertEqual(c["aliases_dropped"], 1)

    def test_an_alias_of_an_unreplicated_pair_is_not_stored(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A", cur="777"),
                    row("2", "rs2", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("3", "rs2", 9.0, "1E-9", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual(self.aliases(), {})


# ─── fail loud ───────────────────────────────────────────────────────────────
class FailLoudTests(_Case):
    def _existing_mirror(self):
        with sqlite3.connect(self.out) as c:
            c.execute("CREATE TABLE sentinel (x)")
            c.execute("INSERT INTO sentinel VALUES (1)")
        return os.path.getsize(self.out)

    def assertUntouched(self, size):
        self.assertEqual(os.path.getsize(self.out), size)
        self.assertFalse(os.path.exists(self.out + ".tmp"))
        with sqlite3.connect(self.out) as c:
            self.assertEqual(c.execute("SELECT x FROM sentinel").fetchone()[0], 1)

    def test_a_renamed_column_aborts_naming_the_column_and_the_file(self):
        bad = [c if c != "PVALUE_MLOG" else "PVALUE-MLOG" for c in HEADER]
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A")], header=bad)
        size = self._existing_mirror()
        with self.assertRaises(build_gwas.BuildError) as e:
            self.build()
        self.assertIn("PVALUE_MLOG", str(e.exception))
        self.assertIn("assoc.zip", str(e.exception))
        self.assertUntouched(size)

    def test_a_short_data_row_aborts_with_its_line_number(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    ["only", "three", "fields"]])
        size = self._existing_mirror()
        with self.assertRaises(build_gwas.BuildError) as e:
            self.build()
        self.assertIn("line 3", str(e.exception))
        self.assertUntouched(size)

    def test_a_missing_studies_column_aborts_naming_the_studies_file(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A")])
        _tsv(self.studies, ["STUDY ACCESSION", "STUDY"], [["GCST_A", "s"]])
        with self.assertRaises(build_gwas.BuildError) as e:
            self.build()
        self.assertIn("COHORT", str(e.exception))
        self.assertIn("studies.tsv", str(e.exception))

    def test_a_missing_efo_map_column_aborts_naming_that_file(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A")])
        _tsv(self.efo, ["Disease trait", "EFO term"], [["d", "t"]])
        with self.assertRaises(build_gwas.BuildError) as e:
            self.build()
        self.assertIn("EFO URI", str(e.exception))
        self.assertIn("efo.tsv", str(e.exception))

    def test_zero_pairs_aborts_and_leaves_an_existing_mirror_alone(self):
        """An empty mirror would silently remove every GWAS statement from `discover`."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        size = self._existing_mirror()
        with self.assertRaises(build_gwas.BuildError) as e:
            self.build()
        self.assertIn("rule R2", str(e.exception))
        self.assertUntouched(size)


# ─── the release date shown to users ─────────────────────────────────────────
class ReleaseDateTests(_Case):
    def _ok(self, **kw):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),), **kw)

    def test_release_flag_wins_over_the_dated_directory_and_the_zip_member(self):
        self._ok(zip_date=(2020, 1, 1, 0, 0, 0))
        self.build(release="2026-12-08", release_dir_date="2026-11-19")
        m = self.meta()
        self.assertEqual((m["release"], m["release_source"]), ("2026-12-08", "flag"))

    def test_a_resolved_dated_directory_beats_the_zip_member_date(self):
        """The zip member date is a file timestamp; the release directory is the
        release. Without --release the directory must win."""
        self._ok(zip_date=(2020, 1, 1, 0, 0, 0))
        self.build(release=None, release_dir_date="2026-11-19")
        m = self.meta()
        self.assertEqual((m["release"], m["release_source"]),
                         ("2026-11-19", "release_dir"))
        self.assertFalse(any("zip member" in s for s in self.log))

    def test_the_zip_member_date_is_a_last_resort_and_warns(self):
        """Research observed the member date equal to the release date, but nothing
        guarantees it, so using it is recorded in the mirror and printed."""
        self._ok(zip_date=(2026, 12, 8, 0, 0, 0))
        self.build(release=None)
        m = self.meta()
        self.assertEqual((m["release"], m["release_source"]),
                         ("2026-12-08", "zip_member"))
        self.assertTrue(any("WARNING" in s and "zip member" in s for s in self.log))

    def test_a_plain_tsv_without_release_fails_rather_than_inventing_a_date(self):
        """A TSV carries no release date at all; a mtime would be the developer's
        download time, printed to the user as a catalog release."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),), zipped=False)
        with self.assertRaises(build_gwas.BuildError) as e:
            self.build(release=None)
        self.assertIn("--release", str(e.exception))
        self.assertFalse(os.path.exists(self.out))

    def test_a_malformed_release_flag_fails(self):
        self._ok()
        with self.assertRaises(build_gwas.BuildError):
            self.build(release="8 December 2026")

    def test_a_plain_tsv_with_release_builds(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),), zipped=False)
        self.build(release="2026-12-08")
        self.assertEqual(self.meta()["release"], "2026-12-08")


# ─── the mirror's own record of what it is ───────────────────────────────────
class MetaAndReportTests(_Case):
    def setUp(self):
        super().setUp()
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.counts = self.build(built_utc="2026-12-10T00:00:00Z")

    def test_meta_records_the_rule_the_citation_and_the_counts(self):
        m = self.meta()
        self.assertEqual(m["rule"], "R2: >=2 PMIDs at p<5e-8, >=1 without UK Biobank")
        self.assertIn("doi:10.1093/nar/gkae1070", m["citation"])
        self.assertEqual(m["built_utc"], "2026-12-10T00:00:00Z")
        self.assertEqual((m["pairs"], m["rsids"]), ("1", "1"))
        self.assertEqual(m["expected_pairs"], str(build_gwas.EXPECTED_PAIRS))

    def test_a_count_far_from_the_measured_one_warns_but_does_not_abort(self):
        """D18: the 38,794 figure may have been measured under the stricter reading and
        the measuring script is gone, so a difference is REPORTED, not corrected."""
        self.assertEqual(self.counts["pairs"], 1)       # nowhere near 38,794
        self.assertTrue(any("WARNING" in s and "38,794" in s for s in self.log))
        self.assertTrue(os.path.exists(self.out))

    def test_the_pair_lookup_is_indexed_on_rsid(self):
        """`discover` does `rsid IN (...)` on every page; a table scan of ~39k rows per
        call is the difference between a mirror and a cost."""
        with sqlite3.connect(self.out) as c:
            plan = " ".join(str(r) for r in c.execute(
                "EXPLAIN QUERY PLAN SELECT * FROM gwas_assoc WHERE rsid IN ('rs1')"))
        self.assertNotIn("SCAN", plan.upper())


class CliTests(_Case):
    def test_usage_errors_exit_2_without_writing_anything(self):
        self.assertEqual(build_gwas.main(["--out", self.out]), 2)
        self.assertEqual(build_gwas.main(["--assoc", "/nope", "--studies", "/nope",
                                          "--efo-map", "/nope", "--out", self.out]), 2)
        self.assertFalse(os.path.exists(self.out))

    def test_download_with_local_paths_is_a_usage_error(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A")])
        self.assertEqual(build_gwas.main(
            ["--download", "--assoc", self.assoc, "--studies", self.studies,
             "--efo-map", self.efo, "--out", self.out]), 2)

    def test_a_build_failure_exits_1(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.assertEqual(build_gwas.main(
            ["--assoc", self.assoc, "--studies", self.studies, "--efo-map", self.efo,
             "--out", self.out, "--release", "2026-12-08"]), 1)

    def test_a_good_build_exits_0(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.assertEqual(build_gwas.main(
            ["--assoc", self.assoc, "--studies", self.studies, "--efo-map", self.efo,
             "--out", self.out, "--release", "2026-12-08"]), 0)
        self.assertEqual(list(self.pairs()), [("rs1", "A")])


# ─── D28 (review round): the ways a row can overstate the evidence ──────────
class CohortLabelTests(_Case):
    """D28. The cohort name is free text. Matching only the exact tokens `UKB` and
    `UKBB` meant every other spelling of the same biobank counted as an independent
    cohort, so R2 stored pairs whose two publications were the same 500,000 people —
    exactly the claim R2 exists to refuse."""

    SPELLINGS = ("UKB", "UKBB", "UK Biobank", "UKBiobank", "UK_Biobank", "UK-Biobank",
                 "ukb", "ukbb", "uk biobank", "UKB-PPP", "UKBiobankWES")

    def test_every_spelling_of_uk_biobank_is_the_same_cohort(self):
        for label in self.SPELLINGS:
            self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                        row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_B")],
                       studies=(("GCST_A", "UKB"), ("GCST_B", label)))
            with self.assertRaises(build_gwas.BuildError, msg=label):
                self.build()

    def test_a_spelling_inside_a_longer_list_is_still_found(self):
        """The column mixes separators: `UKB;FinnGen` in one label, `UKB|FinnGen` across
        two. A study that names UK Biobank among others is a UK Biobank study."""
        for label in ("UKB;FinnGen", "FinnGen, UK Biobank", "AoU|UKBB"):
            self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                        row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_B")],
                       studies=(("GCST_A", "UKB"), ("GCST_B", label)))
            with self.assertRaises(build_gwas.BuildError, msg=label):
                self.build()

    def test_a_different_cohort_that_merely_starts_with_uk_b_is_independent(self):
        """The documented non-match, and the reason the comparison keeps separators:
        collapsing them turns `UK Blood Donors` into `UKBLOODDONORS`, which starts with
        `UKB`. Dropping a genuine replication is as wrong as inventing one."""
        for label in ("UK Blood Donors", "UK Household Longitudinal Study", "UKBEC"):
            self.assertFalse(build_gwas._is_ukb_cohort(label), label)
            self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                        row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_B")],
                       studies=(("GCST_A", "UKB"), ("GCST_B", label)))
            self.assertEqual(self.build()["pairs"], 1, label)

    def test_the_documented_list_is_pinned(self):
        """D28 asks for the list to be documented; pinned here so a quiet edit to either
        half shows up as a failing test rather than as a changed mirror."""
        for label in self.SPELLINGS:
            self.assertTrue(build_gwas._is_ukb_cohort(label), label)
        for label in ("", "FinnGen", "23andMe", "Biobank Japan", "deCODE", "BioVU",
                      "Million Veteran Program", "UK Blood Donors", "UKBEC"):
            self.assertFalse(build_gwas._is_ukb_cohort(label), label)


class RowRejectionTests(_Case):
    def test_a_row_with_no_pubmedid_is_not_a_publication(self):
        """D28. An empty PUBMEDID counted as a distinct PMID (the empty string), so one
        real report plus one unattributed row passed "at least two publications"."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("", "rs1", 8.0, "1E-8", OBO + "A", "GCST_B")],
                   studies=(("GCST_A", "FinnGen"), ("GCST_B", "FinnGen")))
        with self.assertRaises(build_gwas.BuildError):
            self.build()
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("  ", "rs1", 8.0, "1E-8", OBO + "A", "GCST_B"),
                    row("2", "rs1", 8.5, "3E-9", OBO + "A", "GCST_B")],
                   studies=(("GCST_A", "FinnGen"), ("GCST_B", "FinnGen")))
        c = self.build()
        self.assertEqual((c["pairs"], c["rows_no_pmid"]), (1, 1))
        self.assertEqual(self.pairs()[("rs1", "A")]["n_pmids"], 2)

    def test_an_infinite_pvalue_is_not_a_significance(self):
        """D28. `float("inf") > MLOG_CUTOFF` is True, so a row carrying `inf` was kept
        and became the pair's best, and the mirror reported its P-VALUE text as the
        strongest evidence for the claim."""
        for bad in ("inf", "-inf", "Infinity", "nan", "NaN"):
            self.write([row("1", "rs1", bad, "0", OBO + "A", "GCST_A"),
                        row("2", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                        row("3", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A")],
                       studies=(("GCST_A", "FinnGen"),))
            c = self.build()
            self.assertEqual(c["rows_bad_pvalue"], 1, bad)
            p = self.pairs()[("rs1", "A")]
            self.assertEqual((p["n_pmids"], p["best_p"]), (2, "1E-9"), bad)
            self.assertAlmostEqual(p["best_mlog"], 9.0)

    def test_the_report_names_both_new_rejection_counts(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A"),
                    row("", "rs2", 9.0, "1E-9", OBO + "A", "GCST_A"),
                    row("3", "rs3", "inf", "0", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        text = "\n".join(self.log)
        self.assertIn("no PUBMEDID 1", text)
        self.assertIn("unparsable or non-finite PVALUE_MLOG 1", text)


class CompositeTraitTests(_Case):
    """D28, the documented reading: a row whose MAPPED_TRAIT is a list carries one URI
    per trait and becomes one pair per trait, with the row's p-value and publication
    attributed to each. The statement's wording has to be true under that reading."""

    def test_a_composite_row_becomes_one_pair_per_trait(self):
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A," + OBO + "B", "GCST_A",
                        mapped="body mass index, waist-hip ratio"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A," + OBO + "B", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),),
                   efo=((OBO + "A", "body mass index"),
                        (OBO + "B", "waist-hip ratio")))
        self.assertEqual(self.build()["pairs"], 2)
        got = self.pairs()
        self.assertEqual({k[1] for k in got}, {"A", "B"})
        self.assertEqual(got[("rs1", "A")]["trait"], "body mass index")
        self.assertEqual(got[("rs1", "B")]["trait"], "waist-hip ratio")

    def test_the_joined_string_is_never_stored_as_a_trait(self):
        """The alternative reading invents a phenotype no study measured. A row with
        several URIs takes each label from the EFO map, never the comma-joined
        MAPPED_TRAIT text."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A," + OBO + "B", "GCST_A",
                        mapped="body mass index, waist-hip ratio"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A," + OBO + "B", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        for traits in (p["trait"] for p in self.pairs().values()):
            self.assertNotIn(",", traits)

    def test_a_single_uri_row_still_uses_its_own_mapped_trait(self):
        """The counterpart: with exactly one URI the row's own wording is unambiguous
        and is preferred to the bare EFO id."""
        self.write([row("1", "rs1", 9.0, "1E-9", OBO + "A", "GCST_A",
                        mapped="type 2 diabetes"),
                    row("2", "rs1", 8.0, "1E-8", OBO + "A", "GCST_A")],
                   studies=(("GCST_A", "FinnGen"),))
        self.build()
        self.assertEqual(self.pairs()[("rs1", "A")]["trait"], "type 2 diabetes")


if __name__ == "__main__":
    unittest.main()
