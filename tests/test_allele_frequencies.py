"""Hermetic tests for per-variant allele frequencies (allele-frequencies spec): the
`frequencies` helper, `build_allele_freq.py`, the `frequency` object on `query_variant`
and the `frequency` section of `genome_summary`.

The sites fixture is a tiny prepared file written with gzip (header lines as setup.sh
writes them); the build never uses tabix. Genomes are small SQLite files in the style of
test_summary_hooks.py.
"""

from __future__ import annotations

import gzip
import io
import json
import os
import re
import shutil
import signal
import sqlite3
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib
from contextlib import closing, redirect_stderr, redirect_stdout
from types import SimpleNamespace
from unittest import mock

try:
    from test_discover import run
except ImportError:  # pragma: no cover
    from tests.test_discover import run

import build_allele_freq
import build_genome_summary
from tests.test_variant_identity import CATALOG_SCHEMA
from mcp_server import ancestry_inference, summary_checks
from mcp_server import config, frequencies, tools, variant_stats
from mcp_server.errors import GenoscopeError
from mcp_server.schemas import GenomeSummaryOut, VariantsOut

HEADER = ("##fileformat=VCFv4.1\n##genoscope_freq_source=1000 Genomes phase 3 (v5c)\n"
          "##genoscope_freq_samples=2504\n"
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
NO_META_HEADER = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def rec(chrom, pos, ref, alt, ac, af, an=5008, pops=(0.1, 0.2, 0.3, 0.4, 0.5), info=None):
    if info is None:
        info = f"AC={ac};AN={an};AF={af}"
        if pops:
            info += ";" + ";".join(f"{k}_AF={v}" for k, v in
                                   zip(("AFR", "AMR", "EAS", "EUR", "SAS"), pops))
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t100\tPASS\t{info}\n"


def write_sites(path, lines, header=HEADER):
    with gzip.open(path, "wt") as f:
        f.write(header)
        f.writelines(lines)


def _bgzf_block(data: bytes) -> bytes:
    co = zlib.compressobj(6, zlib.DEFLATED, -15)
    c = co.compress(data) + co.flush()
    return (b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(c) + 25)
            + c + struct.pack("<II", zlib.crc32(data), len(data)))


def write_bgzf(path, chunks, eof=True):
    """A real BGZF file: one block per text chunk, then the 28-byte EOF block if `eof`."""
    with open(path, "wb") as f:
        for ch in chunks:
            f.write(_bgzf_block(ch.encode()))
        if eof:
            f.write(_bgzf_block(b""))


def make_genome(path, rows, with_meta=True):
    """rows: (chrom, pos, ref, alt[, rsid])."""
    with closing(sqlite3.connect(path)) as c:
        c.executescript("""
            CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
                rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
                dp INTEGER, gq INTEGER, info TEXT);
            CREATE INDEX idx_variants_pos ON variants(chrom,pos);""")
        for r in rows:
            c.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                      "VALUES (?,?,?,?,?,60,'PASS','0/1',30,60)",
                      (r[0], r[1], r[4] if len(r) > 4 else None, r[2], r[3]))
        if with_meta:
            c.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
            c.executescript(CATALOG_SCHEMA)
            c.execute("INSERT INTO meta VALUES ('build','GRCh37'), ('total_variants',?)", (str(len(rows)),))
        c.commit()


SITES = [
    rec("chr1", 100, "A", "G", 1507, 0.300919, pops=(0.0121, 0.1398, 0.7798, 0.1362, 0.4816)),
    rec("chr1", 200, "A", "AT", 20, 0.00399361),
    rec("chr1", 300, "C", "T", 198, 0.0395367, pops=(0.1, 0.1, 0.1, 0.002, 0.0)),
    rec("chr1", 300, "C", "CA", 3542, 0.707268),
    rec("chr1", 400, "G", "A", 0, 0, pops=(0, 0, 0, 0, 0)),
    rec("chr1", 700, "G", "A", 90, 0.018),
    rec("chr1", 800, "T", "C", 5, 0.001),         # duplicate key, lower AC
    rec("chr1", 800, "T", "C", 9, 0.002),         # duplicate key, higher AC wins
    rec("chr1", 810, "T", "C", 7, 0.5),           # tie: first kept
    rec("chr1", 810, "T", "C", 7, 0.6),
    rec("chr1", 900, "A", "C", 1, 0.0002),        # not in genome: not a collision
    rec("chr1", 900, "A", "C", 2, 0.0004),
    rec("chr2", 10, "A", "T", 3, 0.01),           # genome has no rows on chr2
    rec("chrX", 1000, "A", "G", 1, 0.000264901, an=3775),
]
GENOME = [
    ("chr1", 100, "A", "G", "rs17822931"),   # common SNV
    ("chr1", 200, "A", "AT"),                # seen indel (rare)
    ("chr1", 300, "C", "T"),                 # split multi-allelic: SNV ...
    ("chr1", 300, "C", "CA"),                # ... and indel at the same position
    ("chr1", 400, "G", "A"),                 # AC=0
    ("chr1", 500, "T", "C"),                 # absent SNV: not seen
    ("chr1", 600, "AT", "A"),                # absent indel: not seen
    ("chr1", 700, "g", "a"),                 # lower-case genome alleles
    ("chr1", 800, "T", "C"),
    ("chr1", 810, "T", "C"),
    ("chr1", 900, "G", "T"),
    ("chrX", 1000, "A", "G"),
    ("chrM", 50, "A", "G"),                  # contig the file does not carry
    ("chrUn_gl000", 5, "A", "G"),
]


def build(genome, sites, **kw):
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err), \
            mock.patch.dict(os.environ, {}, clear=False):
        os.environ.pop("ALLELE_FREQ_SITES", None)
        rc = build_allele_freq.main(["--genome", genome, "--sites", sites])
    return rc, out.getvalue(), err.getvalue()


def table(genome):
    with closing(sqlite3.connect(genome)) as c:
        return c.execute("SELECT * FROM variant_freq ORDER BY variant_id").fetchall()


def meta(genome):
    with closing(sqlite3.connect(genome)) as c:
        return dict(c.execute("SELECT key, value FROM meta"))


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.genome = os.path.join(self.tmp, "result.sqlite")
        self.sites = os.path.join(self.tmp, "sites.vcf.gz")
        make_genome(self.genome, GENOME)
        write_sites(self.sites, SITES)

    def built(self):
        rc, out, err = build(self.genome, self.sites)
        self.assertEqual(rc, 0, err)
        return out

    def conn(self, row=True):
        c = sqlite3.connect(self.genome)
        if row:
            c.row_factory = sqlite3.Row
        self.addCleanup(c.close)
        return c

    def look(self, chrom, pos, ref, alt, **kw):
        return frequencies.lookup_frequency(self.conn(), chrom, pos, ref, alt, **kw)


KEYS = {"status", "af", "ac", "an", "band", "populations", "source", "note"}


# ─── step 1: helper ──────────────────────────────────────────────────────────
class HelperTests(Base):
    def test_band_edges_are_inclusive_at_the_lower_edge(self):
        """Rarity wording depends on which side of 5%/1%/0.1% a variant falls; an
        off-by-one at the edge would silently mislabel exactly-at-threshold variants."""
        b = frequencies.band
        self.assertEqual([b(0.05), b(0.0499), b(0.01), b(0.0099), b(0.001), b(0.0009),
                          b(0), b(None)],
                         ["common", "low_frequency", "low_frequency", "rare", "rare",
                          "very_rare", "very_rare", "no_reference"])

    def test_not_built_without_table_and_not_in_genome_is_not_not_seen(self):
        """A caller asking about an allele the person lacks must never be told 'not seen
        among 2,504 people' (it would read as a claim about rarity); and a genome with no
        table must say so rather than guess."""
        d = self.look("chr1", 100, "A", "G")
        self.assertEqual(d["status"], "not_built")
        self.assertEqual(set(d), KEYS)
        self.built()
        d = self.look("chr1", 100, "A", "T")
        self.assertEqual(d["status"], "not_in_genome")
        self.assertNotIn("not seen among", d["note"])
        self.assertEqual(set(d), KEYS)

    def test_seen_snv_carries_file_values(self):
        """The record must be the file's own numbers, not recomputed ones."""
        self.built()
        d = self.look("chr1", 100, "A", "G")
        self.assertEqual((d["status"], d["af"], d["ac"], d["an"], d["band"]),
                         ("seen", 0.300919, 1507, 5008, "common"))
        self.assertEqual(d["populations"], {"AFR": 0.0121, "AMR": 0.1398, "EAS": 0.7798,
                                            "EUR": 0.1362, "SAS": 0.4816})
        self.assertEqual(d["source"], "1000 Genomes phase 3 (v5c)")

    def test_not_seen_wording_and_indel_caveat(self):
        """Unseen indels are often call artefacts, so the caveat must accompany exactly
        them, with the sample count formatted and never the word 'novel'."""
        self.built()
        snv = self.look("chr1", 500, "T", "C")
        self.assertEqual(snv["status"], "not_seen")
        self.assertIn("not seen among 2,504 people in the 1000 Genomes reference set",
                      snv["note"])
        self.assertNotIn("artefact", snv["note"])
        ind = self.look("chr1", 600, "AT", "A")
        self.assertEqual(ind["status"], "not_seen")
        self.assertIn("calling artefact", ind["note"])
        for d in (snv, ind):
            self.assertNotIn("novel", d["note"].lower())

    def test_uncovered_contigs_are_no_reference_never_not_seen(self):
        """chrM and decoy contigs have no reference data; calling them 'not seen' would
        claim rarity the data cannot support (decision D6)."""
        self.built()
        for chrom, pos in (("chrM", 50), ("chrUn_gl000", 5)):
            d = self.look(chrom, pos, "A", "G")
            self.assertEqual(d["status"], "no_reference", chrom)
        self.assertEqual(self.look("MT", 50, "A", "G")["status"], "no_reference")
        self.assertEqual(self.look("chrMT", 50, "A", "G")["status"], "no_reference")

    def test_lower_case_genome_alleles_match_in_build_and_lookup(self):
        """Genome rows may carry lower-case alleles; the build and the lookup must agree
        on one case rule or those variants silently lose their frequency."""
        self.built()
        a = self.look("chr1", 700, "G", "A")
        b = self.look("chr1", 700, "g", "a")
        self.assertEqual(a["status"], "seen")
        self.assertEqual((a["af"], b["status"], b["af"]), (0.018, "seen", 0.018))

    def test_chromosome_spelling_variants_resolve(self):
        """Callers pass '1' or 'chr1'; the genome stores one form. Both must find it,
        in both directions."""
        self.built()
        self.assertEqual(self.look("1", 100, "A", "G")["status"], "seen")
        bare = os.path.join(self.tmp, "bare.sqlite")
        make_genome(bare, [("1", 100, "A", "G")])
        rc, _, err = build(bare, self.sites)
        self.assertEqual(rc, 0, err)
        with closing(sqlite3.connect(bare)) as c:
            self.assertEqual(frequencies.lookup_frequency(c, "chr1", 100, "A", "G")
                             ["status"], "seen")

    def test_chrx_an_is_stored_and_returned_unmodified(self):
        """chrX non-PAR has AN=3775 (males are hemizygous); assuming 5008 would
        misstate the allele count that everything downstream reasons from."""
        self.built()
        self.assertEqual(self.look("chrX", 1000, "A", "G")["an"], 3775)
        self.assertEqual([r[2] for r in table(self.genome)
                          if r[0] == 12], [3775])

    def test_ac_zero_is_seen_very_rare_with_note(self):
        """AC=0 records are listed in the file but nobody carries them; they must read as
        very rare, not as an observed frequency of zero among carriers."""
        self.built()
        d = self.look("chr1", 400, "G", "A")
        self.assertEqual((d["status"], d["ac"], d["band"]), ("seen", 0, "very_rare"))
        self.assertIn("no carriers", d["note"])

    def test_missing_or_corrupt_contigs_meta_is_not_built(self):
        """Without the covered-contig list 'not seen' cannot be told from 'no reference',
        so the helper must degrade to not_built."""
        self.built()
        with closing(sqlite3.connect(self.genome)) as c:
            c.execute("UPDATE meta SET value='{oops' WHERE key='variant_freq_contigs'")
            c.commit()
        self.assertIsNone(frequencies.freq_state(self.conn()))
        self.assertEqual(self.look("chr1", 100, "A", "G")["status"], "not_built")
        with closing(sqlite3.connect(self.genome)) as c:
            c.execute("DELETE FROM meta WHERE key='variant_freq_contigs'")
            c.commit()
        self.assertEqual(self.look("chr1", 100, "A", "G")["status"], "not_built")

    def test_missing_frequency_stamps_cannot_invent_a_reference_panel(self):
        """A rate without its cohort, source or build stamp cannot establish rarity."""
        self.built()
        with closing(sqlite3.connect(self.genome)) as db:
            for key in ("variant_freq_samples", "variant_freq_source", "variant_freq_built_at"):
                with self.subTest(key=key):
                    db.execute("DELETE FROM meta WHERE key=?", (key,))
                    self.assertIsNone(frequencies.freq_state(db))
                    db.rollback()

    def test_builder_never_adds_meta_to_an_incompatible_genome(self):
        """Refuse the old database before staging or replacing any data."""
        with closing(sqlite3.connect(self.genome)) as db, db:
            db.execute("DROP TABLE meta")
        self.assertEqual(build(self.genome, self.sites)[0], 1)
        with closing(sqlite3.connect(self.genome)) as db:
            self.assertIsNone(db.execute("SELECT 1 FROM sqlite_master WHERE name "
                                         "IN ('meta','variant_freq')").fetchone())

    def test_works_on_plain_tuple_and_row_connections(self):
        """config.connect_ro uses sqlite3.Row while other streams may pass tuple rows;
        the helper reads by position so both must give identical answers, and the
        caller's row_factory must be left alone."""
        self.built()
        for row in (False, True):
            c = self.conn(row=row)
            factory = c.row_factory
            d = frequencies.lookup_frequency(c, "chr1", 100, "A", "G")
            self.assertEqual(d["af"], 0.300919)
            bc = frequencies.band_counts(c)
            self.assertEqual(bc["overall"]["snv"]["common"], 2)
            self.assertIs(c.row_factory, factory)


class BandCountsTests(Base):
    def test_split_counts_cover_every_row(self):
        """The summary must account for every stored row: bands + not_seen +
        no_reference per SNV/indel group equals the group's rows, so nothing is lost."""
        self.built()
        bc = frequencies.band_counts(self.conn())
        total = 0
        for view in bc.values():
            for grp in ("snv", "indel_other"):
                total += sum(v for k, v in view[grp].items() if k != "ac_zero")
        self.assertEqual(total, 6 * len(GENOME))
        o = bc["overall"]
        self.assertEqual(o["snv"], {"common": 2, "low_frequency": 2, "rare": 1,
                                    "very_rare": 2, "not_seen": 2, "no_reference": 2,
                                    "ac_zero": 1})
        self.assertEqual(o["indel_other"]["not_seen"], 1)
        self.assertEqual(o["indel_other"]["common"], 1)       # C>CA, AF 0.707
        self.assertEqual(bc["AFR"]["snv"]["ac_zero"], 0)      # global only

    def test_boundary_afs_land_in_the_right_bands(self):
        """The thresholds 5%, 1%, 0.1% are inclusive at the lower edge (decision D5)."""
        g = os.path.join(self.tmp, "b.sqlite")
        s = os.path.join(self.tmp, "b.vcf.gz")
        make_genome(g, [("chr1", i, "A", "G") for i in (1, 2, 3, 4)])
        write_sites(s, [rec("chr1", 1, "A", "G", 250, 0.05), rec("chr1", 2, "A", "G", 50, 0.01),
                        rec("chr1", 3, "A", "G", 5, 0.001), rec("chr1", 4, "A", "G", 1, 0.0009)])
        self.assertEqual(build(g, s)[0], 0)
        with closing(sqlite3.connect(g)) as c:
            snv = frequencies.band_counts(c)["overall"]["snv"]
        self.assertEqual((snv["common"], snv["low_frequency"], snv["rare"], snv["very_rare"]),
                         (1, 1, 1, 1))

    def test_not_built_is_none(self):
        """band_counts must say 'not built' rather than report zeros."""
        self.assertIsNone(frequencies.band_counts(self.conn()))


# ─── step 2: build ───────────────────────────────────────────────────────────
class BuildTests(Base):
    def test_snv_indel_and_split_multiallelic_do_not_cross_contaminate(self):
        """A split multi-allelic gives an SNV and an indel at one position; each genome
        row must get its own allele's frequency."""
        self.built()
        snv = self.look("chr1", 300, "C", "T")
        ind = self.look("chr1", 300, "C", "CA")
        self.assertEqual((snv["af"], snv["ac"], ind["af"], ind["ac"]),
                         (0.0395367, 198, 0.707268, 3542))
        self.assertEqual(self.look("chr1", 200, "A", "AT")["af"], 0.00399361)

    def test_duplicates_keep_highest_ac_first_on_tie_and_count_only_genome_keys(self):
        """A duplicated reference allele must never overstate rarity (highest AC wins)
        nor crash the staging key; collisions are counted so they stay visible."""
        out = self.built()
        self.assertEqual(self.look("chr1", 800, "T", "C")["ac"], 9)
        self.assertEqual(self.look("chr1", 810, "T", "C")["af"], 0.5)
        counts = json.loads(meta(self.genome)["variant_freq_counts"])
        self.assertEqual(counts["duplicate_keys"], 2)     # chr1:900 is not in the genome
        self.assertIn("duplicate_keys 2", out)
        self.assertEqual(len({r[0] for r in table(self.genome)}), len(table(self.genome)))

    def test_counts_identity_and_meta(self):
        """rows = seen + not_seen + no_reference is what lets the summary add up; covered
        contigs include one the genome has no rows on."""
        self.built()
        m = meta(self.genome)
        c = json.loads(m["variant_freq_counts"])
        self.assertEqual(c["rows"], len(GENOME))
        self.assertEqual(c["rows"], c["seen"] + c["not_seen"] + c["no_reference"])
        self.assertEqual((c["seen"], c["ac_zero"], c["not_seen"], c["no_reference"]),
                         (9, 1, 3, 2))
        self.assertEqual(json.loads(m["variant_freq_contigs"]), ["chr1", "chr2", "chrX"])
        self.assertEqual(m["variant_freq_samples"], "2504")
        self.assertEqual(m["variant_freq_sites"], "sites.vcf.gz")
        self.assertTrue(m["variant_freq_built_at"])
        # covered-but-empty contig: a genome row there would be not_seen, not no_reference
        make_genome(self.genome + ".2", [("chr1", 100, "A", "G"), ("chr2", 99, "A", "C")])
        build(self.genome + ".2", self.sites)
        with closing(sqlite3.connect(self.genome + ".2")) as c2:
            self.assertEqual(frequencies.lookup_frequency(c2, "chr2", 99, "A", "C")["status"],
                             "not_seen")

    def test_rerun_is_idempotent(self):
        """The ingest step and the backfill may both run; a rerun must give the same table
        and counts (only built_at may differ)."""
        self.built()
        t1, m1 = table(self.genome), meta(self.genome)
        self.built()
        t2, m2 = table(self.genome), meta(self.genome)
        self.assertEqual(t1, t2)
        m1.pop("variant_freq_built_at"), m2.pop("variant_freq_built_at")
        self.assertEqual(m1, m2)

    def test_stale_staging_file_is_replaced_and_removed(self):
        """A killed run leaves <genome>.freq.tmp; the next run must not trip over it."""
        stale = self.genome + ".freq.tmp"
        with open(stale, "wb") as f:
            f.write(b"garbage")
        self.built()
        self.assertFalse(os.path.exists(stale))

    def test_bad_records_are_skipped_not_fatal(self):
        """A record lacking AC/AN/AF (or with an unparseable one) is skipped and counted
        for matched sites; it must not abort an hour of work (exit 0)."""
        g = os.path.join(self.tmp, "s.sqlite")
        s = os.path.join(self.tmp, "s.vcf.gz")
        make_genome(g, [("chr1", i, "A", "G") for i in range(1, 7)])
        write_sites(s, [rec("chr1", 1, "A", "G", 1, 0.1, info="AN=5008;AF=0.1"),
                        rec("chr1", 2, "A", "G", 1, 0.1, info="AC=x;AN=5008;AF=0.1")]
                    + [rec("chr1", i, "A", "G", 1, 0.1) for i in (3, 4, 5, 6)])
        rc, out, _ = build(g, s)
        self.assertEqual(rc, 0)
        self.assertEqual(json.loads(meta(g)["variant_freq_counts"])["skipped_bad"], 2)
        self.assertEqual(len(table(g)), 4)
        with closing(sqlite3.connect(g)) as c:
            for pos in (1, 2):
                result = frequencies.lookup_frequency(c, "chr1", pos, "A", "G")
                self.assertEqual(result["status"], "no_reference")
                self.assertNotIn("not seen", result["note"])
            counts = frequencies.band_counts(c)["overall"]["snv"]
            self.assertEqual((counts["no_reference"], counts["not_seen"]), (2, 0))

    def test_invalid_frequencies_never_imply_rarity(self):
        """A matching allele with unusable counts is distinct from an absent allele.
        In particular, SQLite silently converts a floating NaN to a NULL."""
        for ac, an, af in [(1, 5, "NaN"), (1, 5, "inf"), (1, 5, -0.5), (1, 5, 2),
                           (-1, 5, 0.1), (6, 5, 1), (0, 0, 0), (0, 5, 0.2),
                           (1, 2**64, 0.1)]:
            with self.subTest(ac=ac, an=an, af=af):
                bad = rec("chr1", 500, "T", "C", ac, af, an)
                write_sites(self.sites, [SITES[0], bad])
                self.built()
                row = self.look("1", 500, "T", "C")
                self.assertEqual((row["status"], row["band"]), ("no_reference", None))
                counts = json.loads(meta(self.genome)["variant_freq_counts"])
                self.assertEqual((counts["seen"], counts["skipped_bad"]), (1, 1))
                for view in frequencies.band_counts(self.conn()).values():
                    for field in ("not_seen", "no_reference"):
                        self.assertEqual(sum(v[field] for v in view.values()), counts[field])
        # A later clean build must retire obsolete rejection markers.
        write_sites(self.sites, [SITES[0]])
        self.built()
        self.assertEqual(self.look("1", 500, "T", "C")["status"], "not_seen")

    def test_every_matching_genome_row_receives_the_site_frequency(self):
        genome = os.path.join(self.tmp, "repeated.sqlite")
        make_genome(genome, [("1", 100, "A", "G"), ("chr1", 100, "a", "g"),
                             ("1", 100, "A", "G"), ("1", 100, "A", "T")])
        write_sites(self.sites, ["\n", "# comment\n", SITES[0]])
        rc, _, err = build(genome, self.sites)
        self.assertEqual(rc, 0, err)
        self.assertEqual([(r[0], r[1]) for r in table(genome)], [(1, 1507), (2, 1507), (3, 1507)])

    def test_valid_duplicate_wins_and_only_usable_population_rates_survive(self):
        bad = rec("chr1", 100, "A", "G", 3000, -0.3)
        good = rec("chr1", 100, "A", "G", 1500, 0.3, pops=("inf", -1, 1.1, 0.4, "NaN"))
        for pair in ((bad, good), (good, bad)):
            write_sites(self.sites, pair)
            self.built()
            row = self.look("1", 100, "A", "G")
            self.assertEqual((row["status"], row["af"]), ("seen", 0.3))
            self.assertEqual(row["populations"], {"EUR": 0.4})
            json.dumps(row, allow_nan=False)
            bands = frequencies.band_counts(self.conn())
            for pop in ("AFR", "AMR", "EAS", "SAS"):
                self.assertEqual(bands[pop]["snv"]["very_rare"], 0)
                self.assertEqual(bands[pop]["snv"]["no_reference"],
                                 bands["overall"]["snv"]["no_reference"] + 1)

    def test_rebuilds_in_same_second_invalidate_stored_counts(self):
        """The summary is keyed by build time. Two distinct imports must not share it."""
        import datetime
        start = datetime.datetime(2025, 1, 1, tzinfo=datetime.timezone.utc)
        with mock.patch.object(build_allele_freq.datetime, "datetime") as clock:
            clock.now.side_effect = [start, start + datetime.timedelta(microseconds=1)]
            self.built()
            with redirect_stdout(io.StringIO()):
                self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 0)
            write_sites(self.sites, [rec("chr1", 100, "A", "G", 1, 0.0002)])
            self.built()
        c = self.conn()
        old = meta(self.genome)["genome_summary_stats"]
        self.assertIsNone(variant_stats.stored_stats(c, old))
        self.assertEqual(frequencies.band_counts(c)["overall"]["snv"]["common"], 0)

    def test_replaced_genome_cannot_inherit_staged_frequencies_or_summary(self):
        """IDs are local to a single upload. A second genome can reuse all of them."""
        for module, target in ((build_allele_freq, "_stream_sites"),
                               (build_genome_summary, "variant_stats")):
            g = self.genome + target
            make_genome(g, [("chr1", 100, "A", "G")])
            make_genome(g + ".new", [("chr3", 42, "T", "C")])
            replacement_meta = meta(g + ".new")
            fn = getattr(module, target)

            def replace(*args):
                result = fn(*args)
                os.replace(g + ".new", g)
                return result

            with self.subTest(target=target), mock.patch.object(module, target, side_effect=replace) as patched:
                if module is build_allele_freq:
                    rc = build(g, self.sites)[0]
                else:
                    with redirect_stderr(io.StringIO()):
                        rc = module.main(["--genome", g])
                self.assertEqual(rc, 1)
                patched.assert_called_once()
                self.assertEqual(meta(g), replacement_meta)
                with closing(sqlite3.connect(g)) as c:
                    self.assertIsNone(frequencies.freq_state(c))

    def test_concurrent_build_cannot_remove_another_builds_staging_file(self):
        import fcntl
        with open(self.genome + ".freq.lock", "w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            with open(self.genome + ".freq.tmp", "wb") as stage:
                stage.write(b"in progress")
            self.assertEqual(build(self.genome, self.sites)[0], 1)
            with open(self.genome + ".freq.tmp", "rb") as stage:
                self.assertEqual(stage.read(), b"in progress")
        self.built()

    def test_unsplit_and_symbolic_records_are_skipped(self):
        """The prep guarantees split records; if a multi-allelic, symbolic or '*' record
        slips through it must not be matched to the wrong allele."""
        g = os.path.join(self.tmp, "u.sqlite")
        s = os.path.join(self.tmp, "u.vcf.gz")
        make_genome(g, [("chr1", 1, "A", "G"), ("chr1", 2, "A", "<DEL>"),
                        ("chr1", 3, "A", "*"), ("chr1", 4, "A", "G")])
        write_sites(s, [rec("chr1", 1, "A", "G,T", 1, "0.1,0.2"),
                        rec("chr1", 2, "A", "<DEL>", 1, 0.1), rec("chr1", 3, "A", "*", 1, 0.1),
                        rec("chr1", 4, "A", "G", 1, 0.1)])
        rc, _, _ = build(g, s)
        self.assertEqual(rc, 0)
        self.assertEqual(json.loads(meta(g)["variant_freq_counts"])["skipped_unsplit"], 3)
        self.assertEqual([r[0] for r in table(g)], [4])      # only the real record matched
        with closing(sqlite3.connect(g)) as c:
            row = frequencies.lookup_frequency(c, "chr1", 1, "A", "G")
            self.assertEqual(row["status"], "no_reference")  # G appears in the unsplit record
            self.assertEqual(frequencies.band_counts(c)["overall"]["snv"]["not_seen"], 0)

    def test_header_fallbacks_warn_and_store_basename(self):
        """A sites file lacking the genoscope header lines still builds with documented
        defaults, and the stored path never leaks a directory."""
        write_sites(self.sites, SITES, header=NO_META_HEADER)
        rc, _, err = build(self.genome, self.sites)
        self.assertEqual(rc, 0)
        self.assertIn("warning", err)
        m = meta(self.genome)
        self.assertEqual((m["variant_freq_source"], m["variant_freq_samples"]),
                         ("1000 Genomes phase 3", "2504"))
        self.assertNotIn(os.sep, m["variant_freq_sites"])

    def test_genome_without_chr_prefix_matches_and_is_covered(self):
        """A genome stored as '1' must match the chr-prefixed file, keep its own contig
        string, and count as covered (not 'no reference')."""
        g = os.path.join(self.tmp, "n.sqlite")
        make_genome(g, [("1", 100, "A", "G"), ("1", 500, "T", "C")])
        self.assertEqual(build(g, self.sites)[0], 0)
        with closing(sqlite3.connect(g)) as c:
            self.assertEqual(c.execute("SELECT v.chrom FROM variant_freq f JOIN variants v "
                                       "ON v.id=f.variant_id").fetchall(), [("1",)])
            self.assertEqual(frequencies.lookup_frequency(c, "1", 500, "T", "C")["status"],
                             "not_seen")

    def test_exit_codes(self):
        """_safe_step treats 2 as 'skipped' and anything else non-zero as failed, so a
        machine without the reference must exit 2 but a misconfigured path exit 1."""
        missing = os.path.join(self.tmp, "nope.vcf.gz")
        self.assertEqual(build(os.path.join(self.tmp, "nogenome"), self.sites)[0], 1)
        self.assertEqual(build(self.genome, missing)[0], 1)
        with mock.patch.dict(os.environ, {"ALLELE_FREQ_SITES": missing}):
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
                self.assertEqual(build_allele_freq.main(["--genome", self.genome]), 1)
        env = {k: v for k, v in os.environ.items() if k != "ALLELE_FREQ_SITES"}
        with mock.patch.dict(os.environ, env, clear=True), \
                mock.patch.object(config, "allele_freq_sites_path", return_value=missing), \
                redirect_stdout(io.StringIO()):
            self.assertEqual(build_allele_freq.main(["--genome", self.genome]), 2)
        empty = os.path.join(self.tmp, "empty.sqlite")
        sqlite3.connect(empty).close()
        self.assertEqual(build(empty, self.sites)[0], 2)

    def test_malformed_sites_fail_with_exit_1_and_keep_previous_table(self):
        """Any unreadable or malformed sites file must exit 1 and leave the previous good
        table, meta and no staging file behind; the genome is never opened for writing."""
        self.built()
        before = (table(self.genome), meta(self.genome))
        bad = {
            "no header": ("##x\n", [rec("chr1", 100, "A", "G", 1, 0.1)]),
            "metadata only": ("##x\n", []),
            "header only": (HEADER, []),
            "reappearing contig": (HEADER, [rec("chr1", 100, "A", "G", 1, 0.1),
                                            rec("chr2", 1, "A", "G", 1, 0.1),
                                            rec("chr1", 200, "A", "G", 1, 0.1)]),
            "short line": (HEADER, ["chr1\t100\t.\tA\tG\n"]),
            "bad pos": (HEADER, [rec("chr1", "x", "A", "G", 1, 0.1)]),
        }
        for name, (header, lines) in bad.items():
            with self.subTest(name):
                write_sites(self.sites, lines, header=header)
                rc, _, err = build(self.genome, self.sites)
                self.assertEqual(rc, 1, err)
                self.assertEqual((table(self.genome), meta(self.genome)), before)
                self.assertFalse(os.path.exists(self.genome + ".freq.tmp"))
        with open(self.sites, "wb") as f:
            f.write(b"this is not gzip")
        self.assertEqual(build(self.genome, self.sites)[0], 1)
        write_sites(self.sites, SITES)
        with open(self.sites, "rb") as f:
            raw = f.read()
        with open(self.sites, "wb") as f:
            f.write(raw[:len(raw) // 2])              # truncated copy
        self.assertEqual(build(self.genome, self.sites)[0], 1)
        self.assertEqual((table(self.genome), meta(self.genome)), before)
        self.assertFalse(os.path.exists(self.genome + ".freq.tmp"))

    def test_lock_timeout_and_swap_failure_leave_old_table(self):
        """The swap is one transaction: a lock held by another writer (exit 1 after the
        timeout) or an error mid-swap must leave the previous table and stamps intact."""
        self.built()
        before = (table(self.genome), meta(self.genome))
        blocker = sqlite3.connect(self.genome, isolation_level=None)
        self.addCleanup(blocker.close)
        blocker.execute("BEGIN IMMEDIATE")
        with mock.patch.object(build_allele_freq, "BUSY_TIMEOUT_S", 0.2):
            rc, _, err = build(self.genome, self.sites)
        blocker.execute("ROLLBACK")
        self.assertEqual(rc, 1)
        self.assertEqual((table(self.genome), meta(self.genome)), before)
        real = sqlite3.Connection

        class Boom(real):
            def executemany(self, sql, *a):
                if "meta" in sql:
                    raise sqlite3.OperationalError("injected")
                return super().executemany(sql, *a)
        orig = sqlite3.connect
        with mock.patch.object(build_allele_freq.sqlite3, "connect",
                               lambda *a, **k: orig(*a, **{**k, "factory": Boom})
                               if k.get("isolation_level", 1) is None else orig(*a, **k)):
            rc, _, _ = build(self.genome, self.sites)
        self.assertEqual(rc, 1)
        self.assertEqual((table(self.genome), meta(self.genome)), before)
        self.assertFalse(os.path.exists(self.genome + ".freq.tmp"))


    def test_wrong_sites_file_is_refused_and_old_table_kept(self):
        """A well-formed VCF without AC/AN/AF (e.g. the dbSNP cache) would otherwise
        replace a good table with an empty one and call every variant 'not seen'."""
        self.built()
        before = (table(self.genome), meta(self.genome))
        write_sites(self.sites, [rec("chr1", p, r, a, 0, 0, info="RS=1")
                                 for p, r, a in ((100, "A", "G"), (200, "A", "AT"))])
        rc, _, err = build(self.genome, self.sites)
        self.assertEqual(rc, 1)
        self.assertIn("refusing", err)
        self.assertEqual((table(self.genome), meta(self.genome)), before)
        # skipped_bad > seen is refused too, even with some good matches
        write_sites(self.sites, [rec("chr1", 100, "A", "G", 1, 0.1),
                                 rec("chr1", 200, "A", "AT", 1, 0.1, info="."),
                                 rec("chr1", 400, "G", "A", 1, 0.1, info=".")])
        self.assertEqual(build(self.genome, self.sites)[0], 1)
        self.assertEqual((table(self.genome), meta(self.genome)), before)
        self.assertFalse(os.path.exists(self.genome + ".freq.tmp"))

    def test_corrupt_deflate_and_genome_errors_are_reported_cleanly(self):
        """A corrupt payload must give exit 1 and no staging file, not a traceback; a
        genome-side database error must not be blamed on the sites file."""
        with open(self.sites, "rb") as f:
            raw = bytearray(f.read())
        for i in range(40, 60):
            raw[i] ^= 0xFF
        with open(self.sites, "wb") as f:
            f.write(raw)
        rc, _, err = build(self.genome, self.sites)
        self.assertEqual(rc, 1)
        self.assertIn("unreadable or malformed", err)
        self.assertFalse(os.path.exists(self.genome + ".freq.tmp"))
        write_sites(self.sites, SITES)
        with mock.patch.object(build_allele_freq, "_stream_sites",
                               side_effect=sqlite3.OperationalError("disk I/O error")):
            rc, _, err = build(self.genome, self.sites)
        self.assertEqual(rc, 1)
        self.assertNotIn("sites file", err)
        self.assertFalse(os.path.exists(self.genome + ".freq.tmp"))

    def test_bgzf_complete_reads_and_truncated_on_block_boundary_is_refused(self):
        """gzip treats a BGZF file cut exactly on a block boundary as a clean EOF and
        would silently drop later contigs; the EOF marker block is what proves completeness."""
        text = HEADER + "".join(SITES)
        first = "".join(SITES[:-1])
        write_bgzf(self.sites, [HEADER + first, SITES[-1]], eof=True)
        rc, _, err = build(self.genome, self.sites)
        self.assertEqual(rc, 0, err)
        self.assertIn("chrX", json.loads(meta(self.genome)["variant_freq_contigs"]))
        before = (table(self.genome), meta(self.genome))
        write_bgzf(self.sites, [HEADER + first], eof=False)    # chrX block lost, clean cut
        rc, _, err = build(self.genome, self.sites)
        self.assertEqual(rc, 1)
        self.assertIn("EOF marker", err)
        self.assertEqual((table(self.genome), meta(self.genome)), before)
        self.assertIn("chrX", text)

    def test_killed_swap_leaves_hot_journal_and_rerun_self_heals(self):
        """SIGKILL between BEGIN IMMEDIATE and COMMIT leaves result.sqlite-journal; without
        recovery every read-only open (the build's own, every MCP tool) fails. The rerun
        must roll it back, keep the old table, and then succeed."""
        self.built()
        before = (table(self.genome), meta(self.genome))
        child = (
            "import os, signal, sqlite3, sys\n"
            f"sys.path.insert(0, {os.path.dirname(os.path.dirname(os.path.abspath(__file__)))!r})\n"
            "import build_allele_freq as b\n"
            "class C(sqlite3.Connection):\n"
            "    def execute(self, sql, *a):\n"
            "        if sql == 'COMMIT':\n"
            "            super().execute('PRAGMA cache_size=8')   # force the cache to spill\n"
            "            super().execute('WITH RECURSIVE n(i) AS (SELECT 1 UNION ALL SELECT i+1 "
            "FROM n WHERE i<20000) INSERT INTO main.variant_freq(variant_id,ac,an,af) "
            "SELECT i+1000000,0,0,0 FROM n')\n"
            "            os.kill(os.getpid(), signal.SIGKILL)\n"
            "        return super().execute(sql, *a)\n"
            "orig = sqlite3.connect\n"
            "sqlite3.connect = lambda *a, **k: orig(*a, **{**k, 'factory': C}) "
            "if k.get('isolation_level', 1) is None else orig(*a, **k)\n"
            f"sys.exit(b.main(['--genome', {self.genome!r}, '--sites', {self.sites!r}]))\n")
        env = {k: v for k, v in os.environ.items() if k != "ALLELE_FREQ_SITES"}
        p = subprocess.run([sys.executable, "-c", child], env=env, capture_output=True)
        self.assertEqual(p.returncode, -signal.SIGKILL, p.stderr)
        self.assertTrue(os.path.exists(self.genome + "-journal"))
        with self.assertRaises(sqlite3.Error):        # the failure mode being recovered from
            with closing(sqlite3.connect(f"file:{self.genome}?mode=ro", uri=True)) as c:
                c.execute("SELECT count(*) FROM variant_freq").fetchall()
        wrong = os.path.join(self.tmp, "wrong.vcf.gz")
        write_sites(wrong, [rec("chr1", 100, "A", "G", 0, 0, info=".")])
        rc, _, err = build(self.genome, wrong)         # heals first, then refuses
        self.assertEqual(rc, 1)
        self.assertIn("refusing", err)
        self.assertFalse(os.path.exists(self.genome + "-journal"))
        self.assertEqual((table(self.genome), meta(self.genome)), before)
        self.assertEqual(build(self.genome, self.sites)[0], 0)

    def test_symbolic_and_star_alts_are_no_reference_not_not_seen(self):
        """The reference set drops symbolic and '*' alleles, so absence says nothing about
        them; calling them 'not seen' would be a claim the data cannot support."""
        g = os.path.join(self.tmp, "sym.sqlite")
        make_genome(g, [("chr1", 1, "A", "<DEL>"), ("chr1", 2, "A", "*"),
                        ("chr1", 3, "A", "G"), ("chr1", 4, "A", "G")])
        write_sites(self.sites, [rec("chr1", 3, "A", "G", 1, 0.1)])
        self.assertEqual(build(g, self.sites)[0], 0)
        with closing(sqlite3.connect(g)) as c:
            self.assertEqual(frequencies.lookup_frequency(c, "chr1", 1, "A", "<DEL>")["status"],
                             "no_reference")
            self.assertEqual(frequencies.lookup_frequency(c, "chr1", 2, "A", "*")["status"],
                             "no_reference")
            self.assertEqual(frequencies.lookup_frequency(c, "chr1", 4, "A", "G")["status"],
                             "not_seen")
            bc = frequencies.band_counts(c)["overall"]
        self.assertEqual((bc["snv"]["not_seen"], bc["snv"]["no_reference"],
                          bc["indel_other"]["no_reference"]), (1, 0, 2))
        c = json.loads(meta(g)["variant_freq_counts"])
        self.assertEqual((c["seen"], c["not_seen"], c["no_reference"]), (1, 1, 2))


# ─── steps 3 and 4: tools ────────────────────────────────────────────────────
class ToolBase(Base):
    def setUp(self):
        super().setUp()
        p = mock.patch.dict(os.environ, {
            "GENOME_DB": self.genome, "SNPEDIA_DB": os.path.join(self.tmp, "no1"),
            "PUBMED_DB": os.path.join(self.tmp, "no2"),
            "PRS_DB": os.path.join(self.tmp, "no3")})
        p.start()
        self.addCleanup(p.stop)

    def anc(self, sp="EUR", conf=0.9):
        return mock.patch.object(ancestry_inference, "infer_population", return_value=SimpleNamespace(
            superpopulation=sp, confidence=conf, markers_used=20))

    def summary(self, sp="EUR"):
        with self.anc(sp) as m:
            out = run(tools.genome_summary())
        self.assertIsInstance(out, GenomeSummaryOut)
        return out, m


class QueryVariantTests(ToolBase):
    def qv(self, **kw):
        out = run(tools.query_variant(**kw))
        self.assertIsInstance(out, VariantsOut)
        return out

    def test_every_record_carries_all_eight_keys_built_or_not(self):
        """Consumers rely on `frequency` being present on every record, so 'not built'
        is stated rather than the key vanishing."""
        for built in (False, True):
            if built:
                self.built()
            d = self.qv(chrom="chr1", pos=300).model_dump()
            self.assertEqual(len(d["variants"]), 2)
            for v in d["variants"]:
                self.assertEqual(set(v["frequency"]), KEYS)
                self.assertEqual(v["frequency"]["status"], "seen" if built else "not_built")

    def test_statuses_through_the_tool(self):
        """query_variant must expose seen / not_seen / no_reference as the helper does."""
        self.built()
        self.assertEqual(self.qv(chrom="chr1", pos=100).variants[0].frequency.band, "common")
        self.assertEqual(self.qv(chrom="chr1", pos=500).variants[0].frequency.status,
                         "not_seen")
        self.assertEqual(self.qv(chrom="chrM", pos=50).variants[0].frequency.status,
                         "no_reference")
        self.assertEqual(self.qv(rsid="rs17822931").variants[0].frequency.af, 0.300919)

    def test_corrupt_contigs_meta_gives_not_built(self):
        """A damaged stamp must not make 'not seen' claims."""
        self.built()
        with closing(sqlite3.connect(self.genome)) as c:
            c.execute("UPDATE meta SET value='nope' WHERE key='variant_freq_contigs'")
            c.commit()
        self.assertEqual(self.qv(chrom="chr1", pos=100).variants[0].frequency.status,
                         "not_built")

    def test_database_error_degrades_to_not_built(self):
        """A frequency-table failure must never fail the genotype lookup."""
        self.built()
        with mock.patch.object(frequencies, "lookup_frequency",
                               side_effect=sqlite3.DatabaseError("boom")):
            out = self.qv(chrom="chr1", pos=100)
        self.assertEqual(out.variants[0].frequency.status, "not_built")
        self.assertTrue(out.variants[0].frequency.note)


class GenomeSummaryTests(ToolBase):
    def groups_add_up(self, fs, rows):
        total = 0
        for grp in (fs.overall.snv, fs.overall.indel_other):
            total += sum(v for k, v in grp.model_dump().items() if k != "ac_zero")
        self.assertEqual(total, rows)

    def test_counts_add_up_population_view_and_wording(self):
        """The section must account for every row, show the inferred population beside
        the overall view with its confidence, and use honest wording."""
        self.built()
        out, m = self.summary("EUR")
        fs = out.frequency
        self.assertEqual(m.call_count, 1)          # ancestry inferred once, reused
        self.assertEqual(fs.rows, len(GENOME))
        self.assertEqual(fs.rows, out.variants.total)
        self.groups_add_up(fs, fs.rows)
        self.assertEqual(fs.overall.snv.not_seen, 2)
        self.assertEqual(fs.overall.indel_other.not_seen, 1)
        self.assertEqual(fs.overall.snv.no_reference, 2)
        self.assertEqual(fs.overall.snv.ac_zero, 1)
        self.assertEqual(fs.population.superpopulation, "EUR")
        self.assertEqual(fs.population.confidence, 0.9)
        # EUR column, not the global one: chr1:100 (0.1362) and four fixture sites at 0.4 are
        # common; chr1:300 C>T has global AF 0.0395 but EUR 0.002 (rare)
        self.assertEqual((fs.population.bands.snv.common, fs.population.bands.snv.rare),
                         (5, 1))
        self.assertEqual(fs.overall.snv.rare, 1)
        self.assertEqual(fs.wording, "not seen among 2,504 people in the 1000 Genomes "
                                     "reference set")
        self.assertEqual(len(fs.notes), 1)
        self.assertIn("calling artefact", fs.notes[0])
        self.assertFalse(hasattr(fs, "global"))
        self.assertNotIn("not built", " ".join(out.notes))

    def test_no_novel_in_frequency_strings(self):
        """'Novel' conventionally means absent from dbSNP, which this data cannot show."""
        self.built()
        out, _ = self.summary()
        text = json.dumps(out.frequency.model_dump()).lower()
        self.assertNotIn("novel", text)
        for fn in (tools.query_variant, tools.genome_summary):
            self.assertNotIn("novel", (fn.__doc__ or "").lower())
        for name in dir(frequencies):
            v = getattr(frequencies, name)
            if isinstance(v, str):
                self.assertNotIn("novel", v.lower(), name)

    def test_indel_caveat_present_even_when_no_unseen_indels(self):
        """The caveat must accompany the reported indel not_seen field even at 0."""
        g = os.path.join(self.tmp, "r.sqlite")
        make_genome(g, [("chr1", 100, "A", "G")])
        build(g, self.sites)
        with mock.patch.dict(os.environ, {"GENOME_DB": g}):
            out, _ = self.summary()
        self.assertEqual(out.frequency.overall.indel_other.not_seen, 0)
        self.assertEqual(len(out.frequency.notes), 1)

    def test_population_view_unavailable_notes_are_top_level(self):
        """With no inferred population the view is null and the reason is a top-level
        note (not hidden inside the section)."""
        self.built()
        out, _ = self.summary(None)
        self.assertIsNone(out.frequency.population)
        self.assertIn("population view unavailable: ancestry could not be inferred", out.notes)
        with mock.patch.object(ancestry_inference, "infer_population", side_effect=GenoscopeError("x")):
            out = run(tools.genome_summary())
        self.assertIsNone(out.frequency.population)
        self.assertIn("population view unavailable: ancestry inference is not available "
                      "on this server", out.notes)
        self.assertEqual(len(out.frequency.notes), 1)

    def test_not_built_gives_null_and_note(self):
        """Genomes ingested before the step must say plainly that frequencies are absent."""
        out, _ = self.summary()
        self.assertIsNone(out.frequency)
        self.assertIn("allele frequencies are not built for this genome "
                      "(run build_allele_freq.py)", out.notes)

    def test_corrupt_contigs_and_malformed_table_degrade(self):
        """A damaged table or stamp must give frequency null plus the note, never an
        error, in the tool and in build_genome_summary (which runs at ingest)."""
        self.built()
        with closing(sqlite3.connect(self.genome)) as c:
            c.execute("UPDATE meta SET value='[' WHERE key='variant_freq_contigs'")
            c.commit()
        out, _ = self.summary()
        self.assertIsNone(out.frequency)
        self.assertIn(frequencies.NOT_BUILT_NOTE, out.notes)
        self.built()
        with closing(sqlite3.connect(self.genome)) as c:
            c.execute("DROP TABLE variant_freq")
            c.execute("CREATE TABLE variant_freq (variant_id INTEGER PRIMARY KEY, junk TEXT)")
            c.commit()
        out, _ = self.summary()
        self.assertIsNone(out.frequency)
        with redirect_stdout(io.StringIO()):
            self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 0)

    def test_stats_with_frequency_but_state_unreadable(self):
        """If the stamps cannot be read while stored stats carry counts, the section is
        null with the note rather than half-filled."""
        self.built()
        with redirect_stdout(io.StringIO()):
            build_genome_summary.main(["--genome", self.genome])
        with mock.patch.object(frequencies, "freq_state", return_value=None):
            out, _ = self.summary()
        self.assertIsNone(out.frequency)
        self.assertIn(frequencies.NOT_BUILT_NOTE, out.notes)
        with mock.patch.object(frequencies, "freq_state",
                               side_effect=sqlite3.DatabaseError("x")):
            out, _ = self.summary()
        self.assertIsNone(out.frequency)

    def test_missing_population_rate_preserves_global_frequency_and_invalidates_v2(self):
        """A missing EUR rate and a measured zero in AFR are different evidence.
        A stale v2 summary must be rejected even when counts and build date match."""
        write_sites(self.sites, [rec("chr1", 100, "A", "G", 1500, 0.3, pops=(0,))])
        self.built()
        row = self.look("1", 100, "A", "G")
        self.assertEqual((row["status"], row["band"], row["populations"]),
                         ("seen", "common", {"AFR": 0}))
        with redirect_stdout(io.StringIO()):
            self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 0)
        out, _ = self.summary("EUR")
        self.assertNotIn(summary_checks.LIVE_NOTE, out.notes)
        overall = out.frequency.overall.snv
        eur = out.frequency.population.bands.snv
        self.assertEqual((overall.common, eur.common, eur.very_rare), (1, 0, 0))
        self.assertEqual(eur.no_reference, overall.no_reference + 1)
        self.assertEqual(eur.not_seen, overall.not_seen)
        other, _ = self.summary("AFR")
        afr = other.frequency.population.bands.snv
        self.assertEqual((afr.very_rare, afr.no_reference), (1, overall.no_reference))

        old = json.loads(meta(self.genome)["genome_summary_stats"])
        old["stats_version"] = 2
        old["frequency"]["EUR"]["snv"].update(very_rare=1, no_reference=overall.no_reference)
        with closing(sqlite3.connect(self.genome)) as c, c:
            c.execute("UPDATE meta SET value=? WHERE key='genome_summary_stats'", (json.dumps(old),))
        recomputed, _ = self.summary("EUR")
        self.assertIn(summary_checks.LIVE_NOTE, recomputed.notes)
        self.assertEqual(recomputed.frequency.population.bands.snv, eur)

    def test_concurrent_refresh_keeps_frequency_counts_and_stamp_together(self):
        from mcp_server import genome_summary

        with closing(sqlite3.connect(self.genome)) as setup:
            self.assertEqual(setup.execute("PRAGMA journal_mode=WAL").fetchone()[0], "wal")
        read_coverage = genome_summary._coverage

        def refresh_after_counts(reader):
            with closing(sqlite3.connect(self.genome)) as writer, writer:
                writer.execute("DELETE FROM variant_freq")
                writer.execute("UPDATE meta SET value='new-source' WHERE key='variant_freq_source'")
                writer.execute("UPDATE meta SET value='new-build' WHERE key='variant_freq_built_at'")
            return read_coverage(reader)

        for stored in (False, True):
            with self.subTest(stored=stored):
                self.built()
                if stored:
                    self.assertEqual(build_genome_summary.main(["--genome", self.genome]), 0)
                before, _ = self.summary()
                self.assertEqual(summary_checks.LIVE_NOTE in before.notes, not stored)
                with mock.patch.object(genome_summary, "_coverage", refresh_after_counts):
                    during, _ = self.summary()
                self.assertEqual(during.frequency, before.frequency)
                after, _ = self.summary()
                self.assertEqual((after.frequency.source, after.frequency.built_at),
                                 ("new-source", "new-build"))
                self.assertEqual(after.frequency.overall.snv.common, 0)
                self.assertNotEqual(before.frequency.overall.snv.common, 0)

    def test_staleness_and_stored_path(self):
        """Stats stored before the frequencies were built (or at the old version) must
        be recomputed live, and a rebuild of the frequencies alone invalidates them
        until build_genome_summary runs again."""
        self.assertEqual(variant_stats.STATS_VERSION, 4)
        live = summary_checks.LIVE_NOTE
        with redirect_stdout(io.StringIO()):
            build_genome_summary.main(["--genome", self.genome])   # stored, no frequencies
        out, _ = self.summary()
        self.assertNotIn(live, out.notes)  # nothing changed since: still valid
        self.assertIsNone(out.frequency)
        self.built()                                               # frequencies afterwards
        out, _ = self.summary()
        self.assertIn(live, out.notes)
        self.assertIsNotNone(out.frequency)
        with redirect_stdout(io.StringIO()):
            build_genome_summary.main(["--genome", self.genome])
        out, _ = self.summary()
        self.assertNotIn(live, out.notes)
        self.assertEqual(out.frequency.rows, len(GENOME))
        self.built()                                               # built_at changes
        with closing(sqlite3.connect(self.genome)) as c:
            c.execute("UPDATE meta SET value='2000-01-01T00:00:00Z' "
                      "WHERE key='variant_freq_built_at'")
            c.commit()
        out, _ = self.summary()
        self.assertIn(live, out.notes)
        with closing(sqlite3.connect(self.genome)) as c:           # version 1 stats
            st = json.loads(c.execute("SELECT value FROM meta WHERE "
                                      "key='genome_summary_stats'").fetchone()[0])
            st["stats_version"] = 1
            c.execute("UPDATE meta SET value=? WHERE key='genome_summary_stats'",
                      (json.dumps(st),))
            c.commit()
        with closing(sqlite3.connect(self.genome)) as c:
            c.row_factory = sqlite3.Row
            self.assertIsNone(variant_stats.stored_stats(c, c.execute(
                "SELECT value FROM meta WHERE key='genome_summary_stats'").fetchone()[0]))


# ─── setup.sh behaviour (stubbed tools, a copy of the script in a temp dir) ──────────────
_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_PIN = 1458224240
_STUBS = {
    "curl": r"""#!/bin/bash
echo "curl $*" >> "$STUB_LOG"
out=""; url=""
while [[ $# -gt 0 ]]; do
  case "$1" in -o) out="$2"; shift 2;; http*) url="$1"; shift;; *) shift;; esac
done
if [[ "$url" == *1000genomes*.vcf.gz ]]; then truncate -s %d "$out"; else echo x > "$out"; fi
if [[ -n "${CURL_FAIL_TBI:-}" && "$url" == *.tbi ]]; then exit 22; fi
""" % _PIN,
    "bcftools": r"""#!/bin/bash
echo "bcftools $*" >> "$STUB_LOG"
if [[ "$1" == index && "$2" == -s ]]; then   # as on the real EBI index: no count metadata
  echo "index does not contain any count metadata" >&2; exit 1; fi
if [[ "$1" == view && "$2" == -h ]]; then
  printf '##contig=<ID=1,assembly=b37,length=249250621>\n##contig=<ID=22,assembly=b37,length=51304566>\n##contig=<ID=MT,assembly=b37,length=16569>\n'; exit 0; fi
if [[ "$1" == index ]]; then for a; do f="$a"; done; touch "$f.tbi"; exit 0; fi
while [[ $# -gt 0 ]]; do if [[ "$1" == -o ]]; then touch "$2"; fi; shift; done
cat >/dev/null 2>&1 || true
""",
    "samtools": "#!/bin/bash\nexit 0\n",
}


class SetupShTests(unittest.TestCase):
    """The setup.sh restructure (steps 2-5 guarded, step 6 always reached) run for real
    with stub curl/bcftools/samtools; a regression here would silently skip the
    frequency prep on machines that already have the dbSNP cache, or re-download 1.4 GB."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)
        self.root = os.path.join(self.tmp, "repo")
        os.makedirs(os.path.join(self.root, "ref"))
        shutil.copy(os.path.join(_REPO, "setup.sh"), self.root)
        with open(os.path.join(self.root, "prepare_reference.sh"), "w") as f:
            f.write('echo "prepare_reference ran"\ncd "$(dirname "$0")/ref"\n'
                    'echo "chr1\t1" > GRCh37_chr.fa.gz.fai; echo x > GRCh37_chr.fa.gz\n'
                    'echo x > GRCh37_chr.fa.gz.gzi\n')
        self.bin = os.path.join(self.tmp, "bin")
        os.makedirs(self.bin)
        for name, body in _STUBS.items():
            self.stub(name, body)
        self.log = os.path.join(self.tmp, "stub.log")
        open(self.log, "w").close()

    def stub(self, name, body):
        p = os.path.join(self.bin, name)
        with open(p, "w") as f:
            f.write(body)
        os.chmod(p, 0o755)

    def run_setup(self, path=None, **env):
        e = {"PATH": f"{self.bin}:/usr/bin:/bin", "STUB_LOG": self.log, "HOME": self.tmp}
        e.update(env)
        r = subprocess.run([shutil.which("bash"), os.path.join(self.root, "setup.sh")], env=e,
                           capture_output=True, text=True, cwd=self.tmp,
                           stdin=subprocess.DEVNULL, timeout=60)
        return r

    def curl_calls(self):
        with open(self.log) as f:
            return [ln for ln in f if ln.startswith("curl")]

    def ref(self, name):
        return os.path.join(self.root, "ref", name)

    def test_fresh_machine_runs_steps_1_to_6_in_order(self):
        """A new machine must still get the reference, the dbSNP cache and then the
        frequency file, in that order, finishing once."""
        r = self.run_setup()
        self.assertEqual(r.returncode, 0, r.stderr)
        steps = re.findall(r"=== Step (\d+)", r.stdout)
        self.assertEqual(steps, ["1", "2", "3", "4", "5", "6"])
        self.assertEqual(r.stdout.count("Setup complete."), 1)
        self.assertTrue(os.path.exists(self.ref("1000G_phase3_sites_GRCh37_chr.vcf.gz.tbi")))
        self.assertTrue(os.path.exists(self.ref("1000G_phase3_sites_GRCh37_chr.vcf.gz")))

    def test_existing_dbsnp_cache_skips_to_step_6(self):
        """Machines that already have the cache (production) must reach the frequency
        step without touching, or downloading, anything dbSNP."""
        for n in ("GRCh37_chr.fa.gz", "GRCh37_chr.fa.gz.fai", "GRCh37_chr.fa.gz.gzi",
                  "dbsnp_GRCh37_chr.vcf.gz", "dbsnp_GRCh37_chr.vcf.gz.tbi"):
            with open(self.ref(n), "w") as f:
                f.write("fake " + n)
        r = self.run_setup()
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("Final cache exists", r.stdout)
        self.assertEqual(re.findall(r"=== Step (\d+)", r.stdout), ["1", "2", "6"])
        self.assertEqual(r.stdout.count("Setup complete."), 1)
        self.assertFalse(any("ncbi" in c for c in self.curl_calls()))
        with open(self.ref("dbsnp_GRCh37_chr.vcf.gz")) as f:
            self.assertEqual(f.read(), "fake dbsnp_GRCh37_chr.vcf.gz")

    def test_complete_raw_file_is_never_redownloaded(self):
        """curl -C - on a complete file gets HTTP 416, which aborts under set -e; the
        pinned size check must keep a complete raw file away from curl entirely."""
        raw = self.ref("1000G_phase3_sites.raw.vcf.gz")
        with open(raw, "wb") as f:
            f.truncate(_PIN)
        with open(raw + ".tbi", "w") as f:
            f.write("x")
        r = self.run_setup(FREQ_ONLY="1")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(self.curl_calls(), [])

    def test_wrong_size_download_fails_loud(self):
        """A truncated download must not be prepared silently."""
        raw = self.ref("1000G_phase3_sites.raw.vcf.gz")
        with open(raw, "wb") as f:
            f.truncate(_PIN - 1)
        self.stub("curl", "#!/bin/bash\nexit 0\n")         # download "succeeds", no growth
        r = self.run_setup(FREQ_ONLY="1")
        self.assertEqual(r.returncode, 1)
        self.assertIn(f"expected {_PIN}", r.stderr)

    def test_interrupted_tbi_download_is_not_taken_as_complete(self):
        """A .tbi cut short by a failed download must be fetched again next time."""
        raw = self.ref("1000G_phase3_sites.raw.vcf.gz")
        with open(raw, "wb") as f:
            f.truncate(_PIN)
        r = self.run_setup(FREQ_ONLY="1", CURL_FAIL_TBI="1")
        self.assertNotEqual(r.returncode, 0)
        self.assertFalse(os.path.exists(raw + ".tbi"))
        r = self.run_setup(FREQ_ONLY="1")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(os.path.exists(raw + ".tbi"))

    def test_freq_raw_missing_or_without_index_exits_1_with_message(self):
        """A named FREQ_RAW is never downloaded; a missing file or index is a clear error,
        not a bcftools failure."""
        raw = os.path.join(self.tmp, "slice.vcf.gz")
        r = self.run_setup(FREQ_ONLY="1", FREQ_RAW=raw)
        self.assertEqual(r.returncode, 1)
        self.assertIn("FREQ_RAW file not found", r.stderr)
        with open(raw, "w") as f:
            f.write("x")
        r = self.run_setup(FREQ_ONLY="1", FREQ_RAW=raw)
        self.assertEqual(r.returncode, 1)
        self.assertIn("index not found", r.stderr)
        self.assertEqual(self.curl_calls(), [])

    def test_freq_only_with_local_raw_needs_no_curl(self):
        """FREQ_ONLY with FREQ_RAW never downloads, so curl must not be required."""
        tools = os.path.join(self.tmp, "nocurl")
        os.makedirs(tools)
        for t in ("cut", "seq", "grep", "mktemp", "date", "mkdir", "dirname", "stat",
                  "nproc", "rm", "mv", "ls", "awk", "cat", "touch", "paste", "printf"):
            w = shutil.which(t)
            if w and not os.path.exists(os.path.join(tools, t)):
                os.symlink(w, os.path.join(tools, t))
        shutil.copy(os.path.join(self.bin, "bcftools"), tools)
        raw = os.path.join(self.tmp, "slice.vcf.gz")
        for n in (raw, raw + ".tbi"):
            with open(n, "w") as f:
                f.write("x")
        r = self.run_setup(FREQ_ONLY="1", FREQ_RAW=raw, PATH=tools,
                           FREQ_OUT=os.path.join(self.tmp, "out", "o.vcf.gz"))
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertTrue(os.path.exists(os.path.join(self.tmp, "out", "o.vcf.gz.tbi")))
        r = self.run_setup(FREQ_ONLY="1", PATH=tools)       # no FREQ_RAW: curl is needed
        self.assertEqual(r.returncode, 1)
        self.assertIn("curl not installed", r.stderr)


class WiringTests(unittest.TestCase):
    def test_ingest_runs_allele_freq_before_genome_summary(self):
        """Stored summary counts depend on frequencies built first in the same genome."""
        from pathlib import Path

        import webapp

        directory = Path(self.enterContext(tempfile.TemporaryDirectory()))
        upload = webapp._Upload("job", directory / "input.vcf", directory)
        calls = []

        def step(job, phase, log_path, job_dir, script, *args):
            if phase in ("allele_freq", "genome_summary"):
                calls.append((phase, job_dir, script, *args))
            return 0

        with mock.patch.object(webapp, "_jobs", {}), \
                mock.patch.object(webapp, "_run_step", side_effect=step), \
                mock.patch.object(webapp, "_run_literature", return_value=""):
            upload.enrich(with_rsid=0)
        self.assertEqual(calls, [
            ("allele_freq", directory, "build_allele_freq.py", "--genome", "result.sqlite"),
            ("genome_summary", directory, "build_genome_summary.py", "--genome", "result.sqlite"),
        ])

    def test_default_sites_path(self):
        """The default prepared-file location and its env override are what setup.sh and
        DEPLOY.md document."""
        with mock.patch.dict(os.environ, {"ALLELE_FREQ_SITES": "/x/y.vcf.gz"}):
            self.assertEqual(config.allele_freq_sites_path(), "/x/y.vcf.gz")
        env = {k: v for k, v in os.environ.items() if k != "ALLELE_FREQ_SITES"}
        with mock.patch.dict(os.environ, env, clear=True):
            self.assertTrue(config.allele_freq_sites_path().endswith(
                "ref/1000G_phase3_sites_GRCh37_chr.vcf.gz"))


if __name__ == "__main__":
    unittest.main()
