"""Hermetic tests for the genoscope-mcp local tools.

Builds tiny fixture SQLite DBs in a temp dir and points the server at them via the
GENOME_DB / SNPEDIA_DB / PUBMED_DB env vars — so these never touch the real
/data files or the running server, and they exercise the lazy per-call path
resolution (config.py). Stdlib only (unittest); run with:

    python -m unittest tests.test_tools        # or: pytest tests/
"""

from __future__ import annotations

import asyncio
import json
import os
import sqlite3
import tempfile
import unittest
from unittest import mock
from contextlib import closing, contextmanager
from pathlib import Path

from tests.test_variant_identity import CATALOG_SCHEMA
from tests.interface_contract import next_args
from mcp_server import config, coordinates
from mcp_server.app import mcp
from mcp_server.resources import _cap_region, mesh_vocabulary_resource
from mcp_server.schemas import (Article, ErrorOut, Finding, FindingsOut,
                                LiteratureOut, VariantOut, VariantsOut)
from mcp_server.tool_guard import cap_response
from mcp_server.tools import query_findings, query_variant, search_literature
from tests import stamp_coverage


def run(coro):
    return asyncio.run(coro)


@contextmanager
def budget(n):
    """Temporarily set the response-size cap (response-size-limit spec) so a test can
    force the trim/hard-error branches without giant fixtures. Restored on exit."""
    key, prev = "GENOSCOPE_MAX_RESPONSE_CHARS", os.environ.get("GENOSCOPE_MAX_RESPONSE_CHARS")
    os.environ[key] = str(n)
    try:
        yield
    finally:
        if prev is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = prev


def _build_genome(path):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
        INSERT INTO meta VALUES ('build', 'GRCh37');
        CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
            rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
            dp INTEGER, gq INTEGER, info TEXT);
        CREATE INDEX idx_rsid ON variants(rsid);
        CREATE INDEX idx_pos ON variants(chrom,pos);
    """)
    c.executescript(CATALOG_SCHEMA)
    c.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                  "VALUES (?,?,?,?,?,?,?,?,?,?)", [
        ("3", 8762685, "rs53576", "A", "G", 60.0, "PASS", "1/1", 40, 99),   # G/G
        ("1", 11796321, "rs1801133", "C", "T", 55.0, "PASS", "0/1", 35, 80),  # C/T
        ("2", 100, "rs_nocall", "A", "G", 10.0, "PASS", "./.", 5, 10),       # dropped
        ("5", 500, "rs99999", "C", "T", 50.0, "PASS", "1/1", 30, 70),       # T/T (plus)
        ("7", 700, "rs55555", "A", "T", 50.0, "PASS", "0/0", 30, 70),       # A/A palindromic
        ("8", 800, "rs66666", "A", "T", 50.0, "PASS", "0/0", 30, 70),       # A/A palindromic
        ("9", 900, "rs54321", "C", "T", 50.0, "PASS", "1/1", 30, 70),       # T/T; cites a retracted paper
        # ACTN3 R577X: the genome was keyed the co-located INDEL rsID (rs1857733425),
        # NOT SNPedia's canonical rs1815739. Plus a decoy indel sharing the site, so
        # the allele-aware fallback must keep the T->C SNV and drop the T->TA indel.
        ("11", 66328095, "rs1857733425", "T", "C", 60.0, "PASS", "1/1", 40, 99),  # C/C
        ("11", 66328095, "rs_indel_decoy", "T", "TA", 60.0, "PASS", "0/1", 40, 99),  # T/TA
        # True multiallelic site: two co-located SNVs (T->C, T->A) the genome both
        # calls, keyed under other rsIDs. A query for rs_multi (covering both ALTs)
        # legitimately resolves to BOTH -> query_variant returns the honest set.
        ("12", 1000, "rs_alt_c", "T", "C", 60.0, "PASS", "0/1", 40, 99),
        ("12", 1000, "rs_alt_a", "T", "A", 60.0, "PASS", "0/1", 40, 99),
        # Two correlated chr6 (HLA-like) findings inside one LD block: G/G and T/T.
        # Their odds ratios must not be multiplied (mcp.spec.md §7.2).
        ("6", 32000000, "rs6001", "A", "G", 60.0, "PASS", "1/1", 40, 99),  # G/G
        ("6", 32500000, "rs6002", "C", "T", 60.0, "PASS", "1/1", 40, 99),  # T/T
    ])
    # Coverage track (mcp.spec.md §7.2): 1-based inclusive intervals, NO
    # variant rows inside them — so a lookup there hits no ALT call and must be
    # disambiguated by callability, not returned as a bare "not found".
    c.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, end INTEGER,"
              " status TEXT, mean_dp REAL, PRIMARY KEY(chrom,start))")
    c.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,?)", [
        ("20", 1000, 2000, "callable", 42.0),     # sequenced, hom-reference here
        ("21", 1, 100, "no_coverage", 0.0),        # site not read
        ("21", 200, 300, "low_coverage", 3.0),     # read too shallowly to call
    ])
    stamp_coverage(c)
    c.commit(); c.close()


def _build_snpedia(path):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE genotype_attrs (rsid TEXT, allele1 TEXT, allele2 TEXT,
            magnitude REAL, repute TEXT, summary TEXT, orientation TEXT);
        CREATE TABLE snpedia_pages (page_id INTEGER, title TEXT, fetched_at TEXT,
            raw_json TEXT);
        CREATE TABLE snpedia_references (page_id INTEGER, pmid TEXT);
        CREATE TABLE gene_lookup (rsid TEXT PRIMARY KEY, gene TEXT);
        CREATE TABLE snpedia_loci (rsid TEXT, chrom TEXT, pos INTEGER,
            ref TEXT, alt TEXT, PRIMARY KEY(rsid,chrom,pos,ref,alt));
        CREATE TABLE ld_blocks (chrom TEXT, start INTEGER, end INTEGER,
            block_id INTEGER, population TEXT,
            PRIMARY KEY(chrom,start,population));
    """)
    # One EUR LD block spanning both chr6 HLA-like findings -> they share a clump.
    c.execute("INSERT INTO ld_blocks VALUES (?,?,?,?,?)",
              ("6", 31000000, 33000000, 1, "EUR"))
    # gene comes solely from the dbSNP GENEINFO lookup table
    c.executemany("INSERT INTO gene_lookup VALUES (?,?)", [
        ("rs53576", "OXTR"), ("rs1801133", "MTHFR"), ("rs1815739", "ACTN3"),
    ])
    # snpedia_loci carries every dbSNP record (with ref/alt) for an rsID. rs1815739
    # has two co-located records (T->C and T->A); rs_multi covers both ALTs of the
    # 12:1000 multiallelic site. Other genotype_attrs rsIDs are absent here -> they
    # exercise the rsID fallback; these exercise the allele-aware position lookup.
    c.executemany("INSERT INTO snpedia_loci VALUES (?,?,?,?,?)", [
        ("rs1815739", "11", 66328095, "T", "C"),
        ("rs1815739", "11", 66328095, "T", "A"),
        ("rs7777777", "12", 1000, "T", "C"),
        ("rs7777777", "12", 1000, "T", "A"),
        # rs8888888 places to 20:1500 — a callable region with NO genome variant, so
        # an rsID lookup resolves the position, finds no ALT, and the coverage track
        # reports homozygous reference (mcp.spec.md §7.2).
        ("rs8888888", "20", 1500, "A", "G"),
        # The two chr6 HLA-like findings, joined to the genome by position.
        ("rs6001", "6", 32000000, "A", "G"),
        ("rs6002", "6", 32500000, "C", "T"),
    ])
    c.executemany("INSERT INTO genotype_attrs VALUES (?,?,?,?,?,?,?)", [
        ("rs53576", "G", "G", 2.5, "Good", "Optimistic and empathetic", "plus"),
        ("rs53576", "A", "A", 2.8, "Bad", "Less empathetic", "plus"),      # user G/G -> no match
        ("rs1801133", "C", "T", 2.2, "Bad", "MTHFR reduced folate", "plus"),
        # non-palindromic strand flip: minus (A;A) complements to plus (T;T) = user
        ("rs99999", "A", "A", 3.0, "Bad", "non-palindromic strand flip", "minus"),
        # palindromic A/T, same strand: (A;A) is the user; (T;T) plus must NOT match A/A
        ("rs55555", "A", "A", 2.0, "Good", "palindromic homozygote A", "plus"),
        ("rs55555", "T", "T", 5.0, "Bad", "palindromic homozygote T", "plus"),
        # palindromic A/T strand flip: minus (T;T) complements to plus (A;A) = user
        ("rs66666", "T", "T", 4.0, "Bad", "palindromic flip, minus == plus A;A", "minus"),
        # User carries rs54321 (T;T). Its SNPedia page cites only a retracted paper
        # (pmid 200) -> a keyword hitting that paper makes one pmid finding the default
        # filter must drop. Page wikitext deliberately omits the keyword 'retractme'.
        ("rs54321", "T", "T", 2.0, "Bad", "carries a retracted citation", "plus"),
        # Two correlated chr6 findings (different magnitudes) in one LD block.
        ("rs6001", "G", "G", 2.3, "Bad", "HLA-region risk A", "plus"),
        ("rs6002", "T", "T", 2.0, "Bad", "HLA-region risk B", "plus"),
        # ACTN3 R577X: SNPedia keys rs1815739; the genome keyed the co-located
        # rs1857733425 at the same site -> only a position join links them.
        ("rs1815739", "C", "C", 2.2, "Good", "muscle performance (ACTN3 R577X)", "plus"),
        ("rs1815739", "C", "T", 2.1, "Good", "ACTN3 R577X heterozygote", "plus"),
    ])
    # rs53576's page. 'prosematch53576' is in the wikitext PROSE; 'rawonlymarker'
    # is ONLY a raw_json key (never in the revision text) — the FTS index over
    # extracted wikitext must match the former and NOT the latter (the raw_json
    # false positive the switch removes; relevance-ranking spec §5).
    raw = json.dumps({"pageid": 7, "title": "Rs53576", "rawonlymarker": "yes",
                      "revisions": [{"*": "{{Rsnum|rsid=53576|Gene=OXTR}}\n"
                                          "The oxytocin receptor gene. "
                                          "prosematch53576 marker."}]})
    c.execute("INSERT INTO snpedia_pages VALUES (?,?,?,?)",
              (7, "Rs53576", "2025-01-01T00:00:00Z", raw))
    c.execute("INSERT INTO snpedia_references VALUES (?,?)", (7, "20724662"))
    # rs54321's page cites only the retracted pmid 200 (its wikitext omits the test
    # keyword 'retractme', so it never produces a snpedia finding for that keyword —
    # isolating the pmid-finding retraction filter).
    c.execute("INSERT INTO snpedia_pages VALUES (?,?,?,?)",
              (10, "Rs54321", "2025-01-01T00:00:00Z",
               json.dumps({"revisions": [{"*": "a variant citing a retracted paper"}]})))
    c.execute("INSERT INTO snpedia_references VALUES (?,?)", (10, "200"))
    c.commit(); c.close()


def _pubtype_xml(*pub_types):
    """A minimal <PubmedArticle> raw_xml carrying just a <PublicationTypeList> —
    exactly the structure build_pubtypes parses (pmid_metadata's re-serialization),
    so the build derives the same evidence_tier/retracted it would from real data."""
    items = "".join(f"<PublicationType>{p}</PublicationType>" for p in pub_types)
    return ("<PubmedArticle><MedlineCitation><Article>"
            f"<PublicationTypeList>{items}</PublicationTypeList>"
            "</Article></MedlineCitation></PubmedArticle>")


def _build_pubmed(path):
    import build_pubtypes
    c = sqlite3.connect(path)
    # raw_xml is present (100% in the real corpus) so build_pubtypes can derive the
    # evidence_tier/retracted columns from <PublicationTypeList>, end to end.
    c.executescript("""
        CREATE TABLE articles (pmid TEXT PRIMARY KEY, title TEXT, abstract TEXT,
            journal TEXT, year INTEGER, doi TEXT, pmcid TEXT, raw_xml TEXT,
            evidence_tier INTEGER, retracted INTEGER);
        CREATE TABLE authors (pmid TEXT, ord INTEGER, last_name TEXT,
            initials TEXT);
        CREATE TABLE pub_types (pmid TEXT, pub_type TEXT);
        CREATE TABLE mesh (pmid TEXT, descriptor TEXT, major INTEGER, ui TEXT);
    """)
    # MeSH descriptors (mesh-enrichment): each chosen NOT to appear in its paper's
    # title/abstract, so a keyword hit can only come via the MeSH leg.
    #   20724662 (cited by carried rs53576) -> 'Social Behavior': query_findings recall
    #   125 (full-text cached) -> 'Hypertension': search_literature recall
    #   'Humans' on several -> the high-frequency check-tag for the vocabulary resource
    c.executemany("INSERT INTO mesh VALUES (?,?,?,?)", [
        ("123", "Empathy", 1, "D004645"),
        ("20724662", "Social Behavior", 1, "D012919"),
        ("20724662", "Humans", 0, "D006801"),
        ("125", "Hypertension", 1, "D006973"),
        ("125", "Humans", 0, "D006801"),
        ("301", "Humans", 0, "D006801"),
        # 300's title has 'powerword' but not 'empathy'; tagged 'Empathy' so a query
        # for 'empathy' hits 123 by TEXT (title) and 300 by MeSH only -> ordering test.
        ("300", "Empathy", 0, "D004645"),
    ])
    c.executemany("INSERT INTO pub_types VALUES (?,?)", [
        ("20724662", "Journal Article"),
        ("20724662", "Randomized Controlled Trial"),
    ])
    # (pmid, title, abstract, journal, year, doi, pmcid, raw_xml). raw_xml's
    # <PublicationType>s drive the tier the build writes (asserted below).
    rows = [
        ("123", "Oxytocin receptor gene and empathy", "studies of rs53576",
         "J Test", 2020, "10.x/y", "PMC1", _pubtype_xml("Journal Article")),
        ("124", "Unrelated paper", "nothing here", "J Other", 2019, None, None,
         _pubtype_xml("Journal Article")),
        # Cited by SNPedia's rs53576 page (snpedia_references 7->20724662). Its
        # abstract carries 'vasopressin' (absent from the genotype summary/wikitext)
        # and its title 'neuropeptide' for the full-text-restriction test. Full text
        # is NOT cached (manifest below) so search_literature excludes it. RCT+Review
        # -> tier 3 (the MAX, not Review's tier 2).
        ("20724662", "Oxytocin neuropeptide study", "vasopressin signaling",
         "J Neuro", 2010, None, None,
         _pubtype_xml("Randomized Controlled Trial", "Review")),
        # Two full-text-cached papers matching a unique word, for offset paging tests.
        ("125", "pagingdoc one", "x", "J", 2021, None, "PMC3",
         _pubtype_xml("Meta-Analysis")),         # tier 4
        ("126", "pagingdoc two", "y", "J", 2020, None, "PMC4",
         _pubtype_xml("Case Reports")),          # tier 1 (unlisted -> default)
        # A retracted meta-analysis: tier=4, retracted=1. Matches 'retractme' (title
        # + abstract); full text cached -> would surface, but the default filter drops
        # it. Exercises retracted_excluded + include_retracted on both tools.
        ("200", "retractme synthesis", "retractme oxytocin retracted study",
         "J Ret", 2018, None, "PMC9",
         _pubtype_xml("Meta-Analysis", "Retracted Publication")),
        # Relevance ranking: 'powerword' is in 300's TITLE (older) and 301's ABSTRACT
        # only (newer). bm25 (title ×10) ranks the title hit first by default;
        # order_by="year" surfaces the newer body hit first; order_by="evidence" uses
        # the merged evidence_tier (301 a meta-analysis tier 4 > 300's plain tier 1)
        # so it leads with 301 — the three orders deliberately disagree.
        ("300", "powerword in the title", "nothing relevant here",
         "J", 2000, None, "PMC300", _pubtype_xml("Journal Article")),   # tier 1
        ("301", "an unrelated heading", "a study of the powerword mechanism",
         "J", 2024, None, "PMC301", _pubtype_xml("Meta-Analysis")),     # tier 4
    ]
    c.executemany("INSERT INTO articles(pmid,title,abstract,journal,year,doi,pmcid,raw_xml) "
                  "VALUES (?,?,?,?,?,?,?,?)", rows)
    c.execute("INSERT INTO authors VALUES (?,?,?,?)", ("123", 1, "Smith", "J"))
    c.commit(); c.close()
    # Materialize evidence_tier + retracted from raw_xml (the standalone build path).
    build_pubtypes.build(path)


def _build_manifest(path):
    # Full-text manifest: search_literature returns only status='downloaded' papers.
    c = sqlite3.connect(path)
    c.execute("CREATE TABLE fulltext (pmid TEXT PRIMARY KEY, pmcid TEXT, status TEXT)")
    c.executemany("INSERT INTO fulltext VALUES (?,?,?)", [
        ("123", "PMC1", "downloaded"),          # full text cached -> searchable
        ("124", None, "no_pmcid"),              # no full text -> excluded
        ("20724662", None, "not_open_access"),  # matches queries but excluded
        ("125", "PMC3", "downloaded"),          # paging fixtures
        ("126", "PMC4", "downloaded"),
        ("200", "PMC9", "downloaded"),          # retracted; default-filtered, not by FT
        ("300", "PMC300", "downloaded"),        # relevance-ranking fixtures
        ("301", "PMC301", "downloaded"),
    ])
    c.commit(); c.close()


class ToolTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = cls.enterClassContext(tempfile.TemporaryDirectory(prefix="genoscope-test-"))
        cls.genome = os.path.join(cls.tmp, "genome.db")
        cls.snpedia = os.path.join(cls.tmp, "snpedia.db")
        cls.pubmed = os.path.join(cls.tmp, "pubmed.db")
        cls.manifest = os.path.join(cls.tmp, "manifest.db")
        _build_genome(cls.genome)
        _build_snpedia(cls.snpedia)
        _build_pubmed(cls.pubmed)
        _build_manifest(cls.manifest)
        # Build the FTS5 relevance indexes the same way the corpus builders do —
        # via the shared population functions (relevance-ranking spec §4), so the
        # ranked/paginated search paths are exercised hermetically.
        import build_search_index
        build_search_index.build_pubmed_index(cls.pubmed)
        build_search_index.build_snpedia_index(cls.snpedia)
        cls.enterClassContext(mock.patch.dict(
            os.environ, GENOME_DB=cls.genome, SNPEDIA_DB=cls.snpedia,
            PUBMED_DB=cls.pubmed, FULLTEXT_MANIFEST=cls.manifest))

    # ── query_variant ──
    def test_variant_by_rsid(self):
        v = run(query_variant(rsid="rs53576"))
        self.assertIsInstance(v, VariantsOut)
        self.assertEqual(v.total_matches, 1)
        self.assertEqual((v.variants[0].chrom, v.variants[0].gt,
                          v.variants[0].filter), ("3", "1/1", "PASS"))

    def test_variant_by_position(self):
        v = run(query_variant(chrom="1", pos=11796321))
        self.assertEqual(v.total_matches, 1)
        self.assertEqual(v.variants[0].rsid, "rs1801133")

    def test_variant_rsid_recovered_via_position_drops_decoy(self):
        # rs1815739 is NOT a key in this genome (it was keyed rs1857733425 at the
        # same GRCh37 site, with a co-located T->TA indel also present). The
        # allele-aware fallback returns the SAME single record as the genome's rsID
        # and EXCLUDES the indel (its alleles aren't in rs1815739's {T->C, T->A}).
        a = run(query_variant(rsid="rs1815739"))
        b = run(query_variant(rsid="rs1857733425"))
        self.assertIsInstance(a, VariantsOut)
        self.assertEqual(a.total_matches, 1)               # decoy dropped, not 2
        self.assertEqual((a.variants[0].chrom, a.variants[0].pos,
                          a.variants[0].gt, a.variants[0].rsid),
                         ("11", 66328095, "1/1", "rs1857733425"))
        self.assertNotIn("TA", [v.alt for v in a.variants])  # indel excluded
        self.assertEqual([v.rsid for v in a.variants],
                         [v.rsid for v in b.variants])

    def test_variant_multiallelic_fallback_returns_all(self):
        # rs7777777 covers both ALTs (T->C, T->A) of the co-located 12:1000 site, and
        # the genome carries both calls under other rsIDs. The fallback can't (and
        # shouldn't) collapse them -> it returns the honest set of both, allele-
        # compatible rows only.
        v = run(query_variant(rsid="rs7777777"))
        self.assertEqual(v.total_matches, 2)
        self.assertEqual({x.alt for x in v.variants}, {"C", "A"})

    def test_variant_not_found_is_structured_error(self):
        # A site with neither a variant nor a callable_regions interval stays an
        # honest not_found — coverage disambiguation never fabricates a negative.
        e = run(query_variant(rsid="rs999999"))
        self.assertIsInstance(e, ErrorOut)
        self.assertEqual(e.error_type, "not_found")
        self.assertEqual(e.entity, "variant")

    def test_variant_requires_input(self):
        e = run(query_variant())
        self.assertIsInstance(e, ErrorOut)

    def test_variant_rejects_mixed_and_partial_forms_before_query_or_liftover(self):
        cases = ({"rsid": "rs53576", "chrom": "3", "pos": 8762685},
                 {"rsid": "rs53576", "chrom": "3"},
                 {"rsid": "rs53576", "pos": 8762685},
                 {"rsid": "rs53576", "chrom": ""},
                 {"chrom": "3"}, {"pos": 8762685})
        for args in cases:
            with self.subTest(args=args), mock.patch.object(
                    config, "connect_ro", wraps=config.connect_ro) as connect, mock.patch.object(
                    coordinates, "lift_to_grch37", return_value=("3", 8762685)) as lift:
                _, result = run(mcp.call_tool("query_variant", {**args, "build": "GRCh38"}))
                result = result.get("result", result)
                self.assertEqual((result["error"], result["error_type"]), (True, "error"))
                self.assertIn("provide either rsid, or both chrom and pos", result["message"])
                connect.assert_not_called()
                lift.assert_not_called()

    def test_bad_lookup_id_has_same_tool_and_resource_error(self):
        _, result = run(mcp.call_tool("query_variant", {"rsid": "gs12"}))
        (resource,) = run(mcp.read_resource("genome://variants/gs12"))
        self.assertEqual(result.get("result", result), json.loads(resource.content))

    # ── coverage track: disambiguate "not found" (mcp.spec.md §7.2) ──
    def test_variant_present_has_variant_status(self):
        # A real ALT call carries status="variant" (the default), distinct from the
        # no-variant statuses below.
        v = run(query_variant(rsid="rs53576"))
        self.assertIsInstance(v, VariantsOut)
        self.assertEqual(v.status, "variant")

    def test_variant_homozygous_reference_by_position(self):
        # 20:1500 is inside a 'callable' interval with no ALT call -> the genome was
        # sequenced here and matches the reference. NOT a bare not_found.
        v = run(query_variant(chrom="20", pos=1500))
        self.assertIsInstance(v, VariantsOut)
        self.assertEqual((v.total_matches, v.status, v.region_mean_dp),
                         (0, "homozygous_reference", 42.0))

    def test_variant_homozygous_reference_by_rsid(self):
        # rsID path: rs8888888 resolves (via snpedia_loci) to 20:1500, no ALT there,
        # callable -> homozygous_reference.
        v = run(query_variant(rsid="rs8888888"))
        self.assertEqual((v.total_matches, v.status), (0, "homozygous_reference"))

    def test_variant_no_coverage(self):
        # 21:50 was not read -> "no_coverage" (we don't know), clinically opposite to
        # homozygous_reference and must not be reported as "you don't carry it".
        v = run(query_variant(chrom="21", pos=50))
        self.assertEqual(v.status, "no_coverage")

    def test_variant_low_coverage_is_no_coverage(self):
        # Read too shallowly to call confidently -> also "no_coverage", not hom-ref.
        v = run(query_variant(chrom="21", pos=250))
        self.assertEqual(v.status, "no_coverage")

    def test_variant_uncovered_site_still_not_found(self):
        # Outside every callable interval and with no variant -> still not_found
        # (no track information for this site).
        e = run(query_variant(chrom="22", pos=5))
        self.assertIsInstance(e, ErrorOut)
        self.assertEqual(e.error_type, "not_found")

    def test_build_callable_regions(self):
        # The ingester maps a 0-based half-open depth BED to 1-based inclusive rows
        # and derives status from depth via the thresholds.
        import build_callable_regions as bc
        self.assertEqual(bc.classify(40, 10, 1), "callable")
        self.assertEqual(bc.classify(3, 10, 1), "low_coverage")
        self.assertEqual(bc.classify(0, 10, 1), "no_coverage")
        bed = os.path.join(self.tmp, "cov.bed")
        with open(bed, "w") as fh:
            fh.write("# comment\n5\t999\t2000\t40\n5\t3000\t3100\t0\n")
        db = os.path.join(self.tmp, "cov.db")
        self.assertEqual(bc.build(bed, db), 2)
        con = sqlite3.connect(db)
        rows = con.execute("SELECT chrom,start,end,status,mean_dp FROM "
                           "callable_regions ORDER BY start").fetchall()
        con.close()
        # BED start 999 (0-based) -> 1000 (1-based inclusive); depth 40 -> callable.
        self.assertEqual(rows[0], ("5", 1000, 2000, "callable", 40.0))
        self.assertEqual(rows[1][3], "no_coverage")

    def test_estimate_callable_regions_from_vcf_depth(self):
        # The estimate asserts "sequenced" (-> hom-ref at uncalled PRS sites) between
        # well-covered candidate sites up to --max-gap apart. A multi-kb stretch without
        # candidate sites is normally a covered hom-ref desert: leaving it untracked
        # mean-imputes real hom-ref genotypes and shrinks scores toward the panel mean
        # (seen on a real 30x WGS), so the default must bridge it. Only a gap wider
        # than --max-gap stays untracked, as does any stretch with a low-depth end.
        import estimate_callable_regions as ecr
        from mcp_server.coverage import build_callable_lookup
        vcf = os.path.join(self.tmp, "est.vcf")
        hdr = ("##fileformat=VCFv4.2\n##FORMAT=<ID=DP,Number=1,Type=Integer,"
               "Description=\"Read depth\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\t"
               "FILTER\tINFO\tFORMAT\tS\n")
        rec = "chr7\t{}\t.\tA\tG\t50\t{}\t.\tGT:DP\t{}:{}\n"
        with open(vcf, "w") as fh:
            fh.write(hdr
                     + rec.format(100, "PASS", "0/1", 30)
                     + rec.format(600, "RefCall", "0/0", 25)    # 500bp: callable
                     + rec.format(900, "PASS", "0/1", 4)        # low depth end
                     + rec.format(1200, "PASS", "0/1", 30)
                     + rec.format(9400, "PASS", "1/1", 30)      # 8.2kb hom-ref desert
                     + rec.format(40000, "PASS", "0/1", 30)     # 30.6kb gap: untracked
                     + rec.format(40300, "PASS", "0/1", 30))
        db = os.path.join(self.tmp, "est.db")
        sqlite3.connect(db).close()
        self.assertEqual(ecr.main([vcf, "--genome", db]), 0)
        con = sqlite3.connect(db)
        rows = con.execute("SELECT chrom,start,end,status FROM callable_regions "
                           "ORDER BY start").fetchall()
        ca = build_callable_lookup(con)
        con.close()
        self.assertEqual(rows, [("chr7", 100, 599, "callable"),
                                ("chr7", 600, 1199, "low_coverage"),
                                ("chr7", 1200, 9400, "callable"),
                                ("chr7", 40000, 40300, "callable")])
        self.assertTrue(ca("7", 350))        # between two DP>=10 sites 500bp apart
        self.assertFalse(ca("7", 750))       # one end only DP 4 -> not asserted
        self.assertTrue(ca("7", 5000))       # hom-ref desert between covered sites
        self.assertFalse(ca("7", 20000))     # inside the >max-gap stretch -> untracked
        self.assertTrue(ca("7", 9400))       # a run includes its last site
        self.assertTrue(ca("7", 40300))

    def test_estimate_callable_regions_skips_without_depth(self):
        # No FORMAT/DP (e.g. a genotyping-array export) -> exit 2, the pipeline's
        # "skipped", and no track is written (scoring keeps the hom-ref default).
        import estimate_callable_regions as ecr
        vcf = os.path.join(self.tmp, "nodp.vcf")
        with open(vcf, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\t"
                     "FILTER\tINFO\tFORMAT\tS\nchr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
        db = os.path.join(self.tmp, "nodp.db")
        sqlite3.connect(db).close()
        self.assertEqual(ecr.main([vcf, "--genome", db]), 2)
        con = sqlite3.connect(db)
        self.assertEqual(con.execute("SELECT count(*) FROM sqlite_master WHERE "
                                     "name='callable_regions'").fetchone()[0], 0)
        con.close()

    def test_build_callable_regions_mosdepth_quantized_gz(self):
        # mosdepth --quantize output (gzipped, 4 cols with a status label instead of a
        # depth) is what the upload form asks for; it must ingest as-is, not fail on
        # float("callable").
        import gzip
        import build_callable_regions as bc
        bed = os.path.join(self.tmp, "out.quantized.bed.gz")
        with gzip.open(bed, "wt") as fh:
            fh.write("5\t0\t999\tno_coverage\n5\t999\t2000\tcallable\n"
                     "5\t2000\t2100\tlow_coverage\n")
        db = os.path.join(self.tmp, "covq.db")
        self.assertEqual(bc.build(bed, db), 3)
        con = sqlite3.connect(db)
        rows = con.execute("SELECT chrom,start,end,status,mean_dp FROM "
                           "callable_regions ORDER BY start").fetchall()
        con.close()
        self.assertEqual(rows[1], ("5", 1000, 2000, "callable", None))
        self.assertEqual([r[3] for r in rows], ["no_coverage", "callable", "low_coverage"])

    # ── build-aware lookups + liftover (mcp.spec.md §8) ──
    def test_build_default_grch37_unchanged(self):
        # Default build is the genome's GRCh37: no liftover, provenance echoes it.
        v = run(query_variant(rsid="rs53576"))
        self.assertIsInstance(v, VariantsOut)
        self.assertEqual((v.query_build, v.lifted_from), ("GRCh37", None))
        # explicit alias spelling resolves to the same build
        self.assertEqual(run(query_variant(chrom="1", pos=11796321,
                                           build="hg19")).query_build, "GRCh37")

    def test_build_unknown_is_structured_error(self):
        e = run(query_variant(chrom="1", pos=11796321, build="hg99"))
        self.assertIsInstance(e, ErrorOut)
        self.assertEqual(e.error_type, "error")

    def test_build_grch38_lifts_before_lookup(self):
        # A GRCh38 coordinate is lifted to GRCh37 before the lookup. Stub the lift
        # (no pyliftover/chain needed) to map a GRCh38 position to rs1801133's GRCh37
        # site; the variant is then found, with provenance recorded.
        from mcp_server import coordinates
        with mock.patch.object(coordinates, "lift_to_grch37", return_value=("1", 11796321)) as lift:
            v = run(query_variant(chrom="1", pos=99999999, build="GRCh38"))
        lift.assert_called_once_with("1", 99999999)
        self.assertIsInstance(v, VariantsOut)
        self.assertEqual(v.variants[0].rsid, "rs1801133")          # GRCh37 site
        self.assertEqual((v.query_build, v.lifted_from),
                         ("GRCh38", "GRCh38 1:99999999"))

    def test_build_grch38_without_chain_is_structured_error(self):
        # GRCh38 requested but the lift can't run (no pyliftover and/or no chain) ->
        # a structured not_found, NOT a silent wrong-build hit.
        prev = os.environ.get("LIFTOVER_CHAIN")
        os.environ["LIFTOVER_CHAIN"] = os.path.join(self.tmp, "no_such.chain.gz")
        try:
            e = run(query_variant(chrom="1", pos=11796321, build="GRCh38"))
        finally:
            if prev is None:
                os.environ.pop("LIFTOVER_CHAIN", None)
            else:
                os.environ["LIFTOVER_CHAIN"] = prev
        self.assertIsInstance(e, ErrorOut)
        self.assertEqual(e.error_type, "not_found")
        self.assertIn(e.entity, ("liftover", "liftover_chain"))

    def test_build_rsid_never_lifted(self):
        # rsIDs are build-independent: build= is honoured in provenance but the rsID
        # path never calls the lift (so it works even with no chain configured).
        v = run(query_variant(rsid="rs53576", build="GRCh38"))
        self.assertIsInstance(v, VariantsOut)
        self.assertEqual((v.query_build, v.lifted_from), ("GRCh38", None))

    # ── query_findings (live allele match) ──
    def test_findings_match_direct_strand(self):
        f = run(query_findings(rsid="rs53576"))
        self.assertIsInstance(f, FindingsOut)
        self.assertEqual(f.total_matches, 1)          # only the (G;G) entry matches
        hit = f.findings[0]
        self.assertEqual((hit.genotype, hit.repute, hit.gene), ("(G;G)", "Good", "OXTR"))
        self.assertEqual(hit.magnitude, 2.5)

    def test_findings_carry_cited_pmids(self):
        # A finding ships with its SNPedia-cited PMIDs (evidence handles) so claims
        # can be backed without a per-finding round-trip; an rsID with no references
        # gets pmids=None.
        f = run(query_findings(rsid="rs53576"))
        self.assertEqual(f.findings[0].pmids, ["20724662"])
        g = run(query_findings(rsid="rs1801133"))
        self.assertIsNone(g.findings[0].pmids)

    def test_findings_opposite_strand_match(self):
        # non-palindromic flip: user T/T (plus); SNPedia (A;A) minus complements to
        # plus (T;T) -> must match. (StabilizedOrientation makes this deterministic.)
        f = run(query_findings(rsid="rs99999"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual(f.findings[0].genotype, "(A;A)")

    def test_findings_palindromic_no_false_positive(self):
        # A/T SNP, user A/A (plus). SNPedia has (A;A) and (T;T) BOTH on plus. Only
        # (A;A) is the user's genotype; (T;T) must NOT match. (The old try-both
        # reverse-complement matched (T;T) too — a false positive.)
        f = run(query_findings(rsid="rs55555"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual(f.findings[0].genotype, "(A;A)")
        self.assertNotIn("(T;T)", [x.genotype for x in f.findings])

    def test_findings_palindromic_strand_flip_recovered(self):
        # A/T SNP, user A/A (plus). SNPedia (T;T) on MINUS complements to plus (A;A)
        # = user -> must match. Only StabilizedOrientation recovers this; a
        # palindrome-skip guard would miss it (a false negative).
        f = run(query_findings(rsid="rs66666"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual(f.findings[0].genotype, "(T;T)")

    def test_findings_position_join_colocated_rsid(self):
        # The ACTN3 bug: SNPedia's page is rs1815739, but the genome variant at the
        # same site is keyed rs1857733425. An rsID join drops it (0 matches); the
        # GRCh37 position join recovers it. Genome call is C/C, orientation plus ->
        # (C;C) "Good", mag 2.2. The (C;T) row must NOT also match (user is C/C), and
        # the co-located decoy indel at the site must not produce a false match.
        f = run(query_findings(gene="ACTN3"))
        self.assertIsInstance(f, FindingsOut)
        self.assertEqual(f.total_matches, 1)
        hit = f.findings[0]
        self.assertEqual((hit.type, hit.id, hit.gene, hit.genotype, hit.repute),
                         ("snpedia", "rs1815739", "ACTN3", "(C;C)", "Good"))
        self.assertEqual(hit.magnitude, 2.2)
        self.assertEqual((str(hit.chrom), hit.pos), ("11", 66328095))

    # ── LD clumping (mcp.spec.md §7.2) ──
    def test_findings_clump_annotates(self):
        # Both chr6 findings sit in one LD block -> same clump_id, clump_size 2.
        # clump=False (default) still returns both, just annotated.
        f = run(query_findings(chrom="6"))
        self.assertEqual(f.total_matches, 2)
        self.assertFalse(f.clumped)
        self.assertEqual({hit.clump_id for hit in f.findings}, {f.findings[0].clump_id})
        self.assertEqual([hit.clump_size for hit in f.findings], [2, 2])

    def test_findings_clump_collapses_to_lead(self):
        # clump=True -> one lead (the higher-magnitude rs6001), the other suppressed
        # into clump_members, with a "don't multiply" note. ORs are never multiplied.
        f = run(query_findings(chrom="6", clump=True))
        self.assertTrue(f.clumped)
        self.assertEqual(f.total_matches, 1)
        lead = f.findings[0]
        self.assertEqual((lead.id, lead.clump_size, lead.clump_members),
                         ("rs6001", 2, ["rs6002"]))
        self.assertIn("do not multiply", lead.clump_note)

    def test_findings_distinct_loci_not_clumped(self):
        # clump_id is stable WITHIN a result set: co-located findings share it, those
        # at distinct loci do not. (It indexes groups in this response, not a global
        # block id — so it's only comparable within one call.)
        by_id = {hit.id: hit for hit in run(query_findings(limit=100)).findings}
        self.assertEqual(by_id["rs6001"].clump_id, by_id["rs6002"].clump_id)
        self.assertNotEqual(by_id["rs6001"].clump_id, by_id["rs53576"].clump_id)

    def test_build_ld_blocks(self):
        import build_ld_blocks as bl
        bed = os.path.join(self.tmp, "ld.bed")
        with open(bed, "w") as fh:
            fh.write("# header\n6\t30999999\t33000000\n6\t33000000\t34000000\t7\n")
        db = os.path.join(self.tmp, "ld.db")
        sqlite3.connect(db).close()
        self.assertEqual(bl.build(bed, db, population="EUR"), 2)
        con = sqlite3.connect(db)
        rows = con.execute("SELECT chrom,start,end,block_id,population FROM "
                           "ld_blocks ORDER BY start").fetchall()
        con.close()
        # 0-based 30999999 -> 1-based 31000000; first block auto-id 0, second explicit 7.
        self.assertEqual(rows[0], ("6", 31000000, 33000000, 0, "EUR"))
        self.assertEqual(rows[1][3], 7)

    def test_gene_symbol_parser(self):
        import build_gene_lookup as b
        # claim-evidence D30: EVERY symbol is kept, joined with `/`. Keeping only the
        # first hid a serious gene listed second (dbSNP writes
        # `LOC100996442:100996442|BRCA1:672`), so `discover`'s sensitivity gene rule
        # never saw the symbol that decides how heavily a finding is labelled.
        self.assertEqual(b.gene_symbol("TAB2:23118|FOO:9"), "TAB2/FOO")
        self.assertEqual(b.gene_symbol("LOC100996442:100996442|BRCA1:672"),
                         "LOC100996442/BRCA1")
        self.assertEqual(b.gene_symbol("DUP:1|DUP:2"), "DUP")      # de-duplicated
        self.assertEqual(b.gene_symbol("|".join(f"G{i}:{i}" for i in range(9))),
                         "G0/G1/G2/G3")                            # capped at four
        self.assertIsNone(b.gene_symbol("."))
        self.assertIsNone(b.gene_symbol(""))

    def test_findings_gene_filter(self):
        f = run(query_findings(gene="MTHFR"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual(f.findings[0].id, "rs1801133")

    def test_findings_magnitude_filter_excludes(self):
        self.assertEqual(run(query_findings(min_magnitude=9)).total_matches, 0)

    def test_findings_bad_order_by(self):
        self.assertIsInstance(run(query_findings(order_by="nope")), ErrorOut)

    # ── generic findings: type=snpedia | pmid (mcp.spec.md §8) ──
    def test_findings_content_is_wikitext(self):
        # A snpedia finding's content is its full SNPedia page wikitext, always.
        h = run(query_findings(rsid="rs53576")).findings[0]
        self.assertEqual((h.type, h.id, h.variant_id), ("snpedia", "rs53576", "rs53576"))
        self.assertIn("oxytocin", (h.content or "").lower())
        self.assertEqual(h.pmids, ["20724662"])      # the page's cited PMIDs

    def test_findings_keyword_emits_snpedia_and_pmid(self):
        # 'oxytocin' is in rs53576's wikitext (snpedia finding) AND in the title of a
        # paper SNPedia cites for it (pmid finding) — both are returned. The retracted
        # paper is filtered out explicitly: it matches this keyword too, and since
        # 2026-12-14 the default keeps it, which would make this a three-finding query
        # about something other than the two kinds it is named for.
        f = run(query_findings(keyword="oxytocin", include_retracted=False))
        self.assertEqual(f.total_matches, 2)
        by_type = {x.type: x for x in f.findings}
        self.assertEqual(by_type["snpedia"].id, "rs53576")
        self.assertIn("oxytocin", (by_type["snpedia"].content or "").lower())
        self.assertEqual((by_type["pmid"].id, by_type["pmid"].variant_id),
                         ("20724662", "rs53576"))

    def test_findings_pmid_finding_shape(self):
        # 'vasopressin' is only in a cited paper's abstract -> a single pmid finding.
        f = run(query_findings(keyword="vasopressin"))
        self.assertEqual(f.total_matches, 1)
        p = f.findings[0]
        self.assertEqual((p.type, p.id, p.variant_id), ("pmid", "20724662", "rs53576"))
        self.assertEqual(p.summary, "Oxytocin neuropeptide study")   # = paper title
        self.assertIn("vasopressin", (p.content or "").lower())      # = abstract
        self.assertEqual((p.year, p.journal), (2010, "J Neuro"))
        self.assertIn("Randomized Controlled Trial", p.pub_types)    # evidence signal
        # RCT (tier 3) + Review (tier 2) -> evidence_tier=3 (the MAX), surfaced on the
        # pmid finding from query_findings (not only search_literature).
        self.assertEqual(p.evidence_tier, 3)
        self.assertIsNone(p.magnitude)        # SNPedia scoring n/a for a paper
        self.assertIsNone(p.pmids)            # its reference list is deferred

    def test_findings_keyword_summary_emits_snpedia_only(self):
        # 'empathetic' is in the genotype summary only -> a snpedia finding, no pmid.
        f = run(query_findings(keyword="empathetic"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual((f.findings[0].type, f.findings[0].id), ("snpedia", "rs53576"))

    def test_findings_keyword_no_match(self):
        self.assertEqual(run(query_findings(keyword="qwzxnotaword")).total_matches, 0)

    def test_findings_pmid_excludes_retracted_by_default(self):
        # 'retractme' is in a retracted cited paper's abstract (pmid 200), and in no
        # genotype summary/wikitext -> the only candidate finding is that pmid. Asking
        # for the filter drops it and surfaces the count (Rule 11 / spec §3), so the
        # result is empty but the exclusion is visible. Passed explicitly: the default
        # became include_retracted=True on 2026-12-14.
        f = run(query_findings(keyword="retractme", include_retracted=False))
        self.assertEqual((f.total_matches, f.retracted_excluded), (0, 1))

    def test_findings_pmid_returns_retracted_by_default_and_flags_it(self):
        """Owner decision 2026-12-14: retracted papers are returned rather than dropped.
        The flag is the whole safety of that: `retracted_excluded` goes to 0 exactly when
        they are included, so without `retracted` on the finding itself a retracted paper
        would arrive with a title, an abstract and an `evidence_tier` saying how strong
        the evidence is, and nothing saying it had been withdrawn."""
        f = run(query_findings(keyword="retractme"))
        self.assertEqual((f.total_matches, f.retracted_excluded), (1, 0))
        self.assertEqual(f.findings[0].id, "200")
        self.assertIs(f.findings[0].retracted, True)

    def test_findings_pmid_include_retracted_opt_in(self):
        # The opt-in returns the retracted pmid finding with its tier, count back to 0.
        f = run(query_findings(keyword="retractme", include_retracted=True))
        self.assertEqual((f.total_matches, f.retracted_excluded), (1, 0))
        p = f.findings[0]
        self.assertEqual((p.type, p.id, p.evidence_tier), ("pmid", "200", 4))

    def test_findings_offset_pagination(self):
        # Contiguous, non-overlapping pages over a stable (id-tiebroken) order;
        # total_matches stays the full count regardless of offset.
        full = [f.id for f in run(query_findings(limit=100)).findings]
        self.assertGreaterEqual(len(full), 6)
        a = run(query_findings(limit=3, offset=0))
        b = run(query_findings(**next_args(a)))
        self.assertEqual([f.id for f in a.findings], full[:3])
        self.assertEqual([f.id for f in b.findings], full[3:6])
        self.assertEqual((a.total_matches, b.total_matches), (len(full), len(full)))
        self.assertFalse(set(f.id for f in a.findings) & set(f.id for f in b.findings))

    # ── search_literature (local PubMed) ──
    def test_literature(self):
        # 'oxytocin' matches 123 (full text cached) and 20724662 (not cached); the
        # full-text restriction keeps only 123. Retracted papers are filtered out
        # explicitly: the retracted one is cached and matches, and the default has kept
        # it since 2026-12-14 -- this test is about the full-text restriction.
        r = run(search_literature(query="oxytocin", include_retracted=False))
        self.assertIsInstance(r, LiteratureOut)
        self.assertEqual(r.total_matches, 1)
        a = r.articles[0]
        self.assertEqual((a.pmid, a.has_fulltext, a.authors), ("123", True, ["Smith J"]))

    def test_literature_restricted_to_fulltext(self):
        # 20724662 matches 'neuropeptide' but its full text isn't cached -> excluded.
        self.assertEqual(run(search_literature(query="neuropeptide")).total_matches, 0)
        # 123's full text IS cached -> returned. 'receptor' is unique to 123's title
        # and matches no MeSH tag, so it isolates the full-text restriction.
        e = run(search_literature(query="receptor"))
        self.assertEqual((e.total_matches, e.articles[0].pmid), (1, "123"))

    def test_literature_offset_pagination(self):
        # Newest-first, pmid-tiebroken order; offset pages through it.
        both = [a.pmid for a in run(search_literature(query="pagingdoc",
                                                      max_results=10)).articles]
        self.assertEqual(both, ["125", "126"])          # 2021 before 2020
        first = run(search_literature(query="pagingdoc", max_results=1))
        pg = run(search_literature(**next_args(first)))
        self.assertEqual((pg.total_matches, [a.pmid for a in pg.articles]),
                         (2, ["126"]))

    # ── evidence tier + retraction (evidence-tier.spec.md) ──
    def test_pubtype_tier_mapping(self):
        # The fixed {PublicationType -> tier} dict, the MAX rule, and tier-1 default
        # for unlisted/no-type — the heart of build_pubtypes. WHY: a meta-analysis
        # and a case report must not score equal; a multi-type paper takes its
        # strongest design (max), not the last-seen or weakest.
        from build_pubtypes import tier_and_retracted
        self.assertEqual(tier_and_retracted(["Meta-Analysis"]), (4, 0))
        self.assertEqual(tier_and_retracted(["Systematic Review"]), (4, 0))
        self.assertEqual(tier_and_retracted(["Randomized Controlled Trial"]), (3, 0))
        self.assertEqual(tier_and_retracted(["Clinical Trial, Phase III"]), (3, 0))
        self.assertEqual(tier_and_retracted(["Controlled Clinical Trial"]), (3, 0))
        self.assertEqual(tier_and_retracted(["Review"]), (2, 0))
        self.assertEqual(tier_and_retracted(["Case Reports"]), (1, 0))
        # MAX, not last-seen or lower: RCT (3) + Review (2) -> 3.
        self.assertEqual(tier_and_retracted(
            ["Review", "Randomized Controlled Trial"]), (3, 0))
        # Unlisted-only and empty both fall to tier 1 (never NULL).
        self.assertEqual(tier_and_retracted(["Journal Article"]), (1, 0))
        self.assertEqual(tier_and_retracted([]), (1, 0))
        # Retraction is orthogonal: a retracted meta-analysis stays tier 4.
        self.assertEqual(tier_and_retracted(
            ["Meta-Analysis", "Retracted Publication"]), (4, 1))

    def test_build_pubtypes_writes_columns(self):
        # The standalone build populated evidence_tier/retracted on the fixture's
        # articles directly from raw_xml — never NULL (tier 1 is the floor).
        con = sqlite3.connect(self.pubmed)
        got = dict(con.execute(
            "SELECT pmid, evidence_tier FROM articles").fetchall())
        ret = dict(con.execute(
            "SELECT pmid, retracted FROM articles").fetchall())
        con.close()
        self.assertEqual(got["125"], 4)        # Meta-Analysis
        self.assertEqual(got["126"], 1)        # Case Reports -> default tier 1
        self.assertEqual(got["20724662"], 3)   # RCT+Review -> max 3
        self.assertEqual(got["200"], 4)        # retracted meta-analysis: still tier 4
        self.assertNotIn(None, got.values())   # NULL is never written
        self.assertEqual(ret["200"], 1)
        self.assertEqual(ret["125"], 0)

    def test_literature_carries_evidence_tier(self):
        # search_literature surfaces evidence_tier on each article (a returned field).
        a = run(search_literature(query="pagingdoc", max_results=10)).articles
        by_pmid = {x.pmid: x for x in a}
        self.assertEqual(by_pmid["125"].evidence_tier, 4)   # Meta-Analysis
        self.assertEqual(by_pmid["126"].evidence_tier, 1)   # Case Reports

    def test_literature_excludes_retracted_by_default(self):
        # 'retractme' matches only pmid 200 (a retracted, full-text-cached paper).
        # With the filter asked for: excluded from results, surfaced as
        # retracted_excluded (NOT a silent drop — Rule 11 / spec §3). Passed explicitly
        # since the default became include_retracted=True on 2026-12-14.
        r = run(search_literature(query="retractme", include_retracted=False))
        self.assertEqual((r.total_matches, r.returned), (0, 0))
        self.assertEqual(r.retracted_excluded, 1)

    def test_literature_returns_retracted_by_default_and_flags_it(self):
        """The counterpart of the filtered case: the paper comes back, nothing is counted
        as excluded, and `retracted` is true on the article so a reader can tell. See
        test_findings_pmid_returns_retracted_by_default_and_flags_it for why the flag
        carries the whole weight here."""
        r = run(search_literature(query="retractme"))
        self.assertEqual((r.total_matches, r.returned), (1, 1))
        self.assertEqual(r.retracted_excluded, 0)
        self.assertEqual(r.articles[0].pmid, "200")
        self.assertIs(r.articles[0].retracted, True)

    def test_a_paper_that_was_not_retracted_is_flagged_false_not_null(self):
        """The flag must distinguish "known not retracted" from "the corpus cannot say":
        a null would otherwise be read as a clean paper. This fixture has the column, so
        an ordinary paper is False."""
        r = run(search_literature(query="receptor"))
        self.assertIs(r.articles[0].retracted, False)

    def test_literature_include_retracted_opt_in(self):
        # The escape hatch returns the retracted paper and zeroes the excluded count.
        r = run(search_literature(query="retractme", include_retracted=True))
        self.assertEqual((r.total_matches, r.retracted_excluded), (1, 0))
        self.assertEqual(r.articles[0].pmid, "200")
        self.assertEqual(r.articles[0].evidence_tier, 4)

    def test_literature_retracted_excluded_zero_explicit(self):
        # A query hitting no retracted paper still reports the count explicitly (0),
        # so the absence of a drop is visible, not inferred.
        r = run(search_literature(query="pagingdoc"))
        self.assertEqual(r.retracted_excluded, 0)

    def test_fetch_by_pmid_unrestricted_returns_retracted(self):
        # The single-PMID fetch is the citation-chasing escape hatch: it returns the
        # retracted paper directly (no default filter on the addressable lookup).
        r = run(search_literature(pmid="200"))
        self.assertIsInstance(r, LiteratureOut)
        self.assertEqual((r.articles[0].pmid, r.articles[0].evidence_tier), ("200", 4))

    # ── region resource: build-aware (build-liftover) ──
    def test_region_grch37_default(self):
        from mcp_server.resources import _region
        out = _region("6", 31000000, 33000000)  # default GRCh37
        self.assertEqual((out["query_build"], out["lifted_from"]), ("GRCh37", None))
        self.assertEqual({v["rsid"] for v in out["variants"]}, {"rs6001", "rs6002"})

    def test_region_grch38_lifts_both_endpoints(self):
        # A GRCh38 window is lifted (both endpoints) onto the chr6 GRCh37 block before
        # the lookup. Stub the lift so no pyliftover/chain is needed.
        from mcp_server.resources import region_resource_build
        with mock.patch.object(coordinates, "lift_to_grch37",
                               side_effect=[("6", 31000000), ("6", 33000000)]) as lift:
            out = json.loads(run(region_resource_build("GRCh38", "6", "40000000", "60000000")))
        self.assertEqual(lift.call_args_list, [mock.call("6", 40000000), mock.call("6", 60000000)])
        self.assertEqual(out["query_build"], "GRCh38")
        self.assertEqual(out["lifted_from"], "GRCh38 6:40000000-60000000")
        self.assertEqual({v["rsid"] for v in out["variants"]}, {"rs6001", "rs6002"})

    def test_coordinate_bounds_match_between_tool_and_resources(self):
        for build in ("GRCh37", "GRCh38"):
            for value in (0, -1, 2**31, 10**20):
                with self.subTest(build=build, value=value), mock.patch.object(
                        config, "connect_ro", wraps=config.connect_ro) as connect, mock.patch.object(
                        coordinates, "lift_to_grch37", return_value=("6", 32000000)) as lift:
                    _, result = run(mcp.call_tool(
                        "query_variant", {"chrom": "6", "pos": value, "build": build}))
                    result = result.get("result", result)
                    self.assertEqual((result["error"], result["error_type"], result["entity"]),
                                     (True, "error", "coordinate"))
                    prefix = "genome://region" if build == "GRCh37" else "genome://region/GRCh38"
                    for bounds in (f"{value}/32000000", f"1/{value}"):
                        (region,) = run(mcp.read_resource(f"{prefix}/6/{bounds}"))
                        payload = json.loads(region.content)
                        for key in ("error", "error_type", "entity", "message"):
                            self.assertEqual(payload[key], result[key])
                    connect.assert_not_called()
                    lift.assert_not_called()

    def test_region_rejects_reversed_or_malformed_input_before_query_or_liftover(self):
        for prefix in ("genome://region", "genome://region/GRCh38"):
            for bounds, message in (("60000000/40000000", "start must be less than or equal to end"),
                                    ("1.5/40000000", "must be integers")):
                with self.subTest(prefix=prefix, bounds=bounds), mock.patch.object(
                        config, "connect_ro", wraps=config.connect_ro) as connect, mock.patch.object(
                        coordinates, "lift_to_grch37",
                        side_effect=[("6", 33000000), ("6", 31000000)]) as lift:
                    (region,) = run(mcp.read_resource(f"{prefix}/6/{bounds}"))
                    payload = json.loads(region.content)
                    self.assertEqual((payload["error"], payload["error_type"], payload["entity"]),
                                     (True, "error", "coordinate"))
                    self.assertIn(message, payload["message"])
                    connect.assert_not_called()
                    lift.assert_not_called()

    def test_region_preserves_reverse_strand_liftover(self):
        chain = Path(self.enterContext(tempfile.TemporaryDirectory())) / "reverse.chain"
        chain.write_text("chain 1 chr6 100000000 + 39999999 42000000 "
                         "chr6 100000000 - 67000000 69000001 1\n2000001\n\n")
        with mock.patch.dict(os.environ, LIFTOVER_CHAIN=str(chain)), mock.patch.dict(
                coordinates._LIFTOVER, clear=True):
            (region,) = run(mcp.read_resource("genome://region/GRCh38/6/40000000/42000000"))
        payload = json.loads(region.content)
        self.assertEqual((payload["start"], payload["end"]), (31000000, 33000000))
        self.assertEqual(payload["lifted_from"], "GRCh38 6:40000000-42000000")
        self.assertEqual([v["rsid"] for v in payload["variants"]], ["rs6001", "rs6002"])

    def test_region_unknown_build_is_structured_error(self):
        from mcp_server.resources import _region
        out = _region("6", 1, 2, build="hg99")
        self.assertTrue(out.get("error"))

    # ── fetch one article by PMID (tool branch + resource) ──
    def test_article_by_pmid(self):
        r = run(search_literature(pmid="123"))
        self.assertIsInstance(r, LiteratureOut)
        self.assertEqual((r.total_matches, r.returned), (1, 1))
        a = r.articles[0]
        self.assertEqual((a.pmid, a.has_fulltext), ("123", True))
        self.assertIn("rs53576", a.abstract)

    def test_article_pmid_normalized(self):
        # 'PMID: 123' / 'pmid123' resolve to the same record as '123'.
        self.assertEqual(run(search_literature(pmid="PMID: 123")).articles[0].pmid,
                         "123")

    def test_article_pmid_no_fulltext_flag(self):
        # 124 has no PMCID -> has_fulltext is False (the no_pmcid case).
        self.assertFalse(run(search_literature(pmid="124")).articles[0].has_fulltext)

    def test_article_pmid_not_found(self):
        e = run(search_literature(pmid="999"))
        self.assertIsInstance(e, ErrorOut)
        self.assertEqual((e.error_type, e.entity), ("not_found", "article"))

    def test_search_literature_requires_query_or_pmid(self):
        self.assertIsInstance(run(search_literature()), ErrorOut)

    def test_article_resource(self):
        from mcp_server.resources import article_resource
        out = json.loads(run(article_resource("123")))
        self.assertEqual(out["articles"][0]["pmid"], "123")
        # a missing PMID surfaces as a structured error payload in the resource too
        miss = json.loads(run(article_resource("999")))
        self.assertEqual(miss["error_type"], "not_found")

    # ── lazy path resolution (config) ──
    def test_genome_db_resolved_lazily(self):
        # repoint mid-process; tools must pick it up without reimport/restart
        prev = os.environ["GENOME_DB"]
        os.environ["GENOME_DB"] = os.path.join(self.tmp, "does_not_exist.db")
        try:
            e = run(query_variant(rsid="rs53576"))
            self.assertIsInstance(e, ErrorOut)
            self.assertEqual(e.entity, "genome")     # missing file -> structured not_found
        finally:
            os.environ["GENOME_DB"] = prev
        # restored: works again
        self.assertIsInstance(run(query_variant(rsid="rs53576")), VariantsOut)

    # ── relevance ranking: search_literature (FTS5 + BM25) ──
    def test_literature_title_hit_outranks_body_only(self):
        # 'powerword' is in 300's TITLE (older) and 301's ABSTRACT only (newer).
        # The whole point of the spec: a title hit must come first under the
        # default relevance order (bm25 title ×10), even though 301 is newer — the
        # year-desc bug buried exactly such a paper.
        r = run(search_literature(query="powerword"))
        self.assertIsInstance(r, LiteratureOut)
        self.assertEqual(r.total_matches, 2)
        self.assertEqual([a.pmid for a in r.articles], ["300", "301"])
        # bm25 score is surfaced (more negative = more relevant), title hit lower.
        self.assertIsNotNone(r.articles[0].score)
        self.assertLess(r.articles[0].score, r.articles[1].score)

    def test_literature_default_is_relevance_not_year(self):
        # Default (no order_by) is relevance, NOT year: the older title hit (300)
        # outranks the newer body hit (301). Proves the default flipped off year.
        self.assertEqual(
            [a.pmid for a in run(search_literature(query="powerword")).articles],
            ["300", "301"])

    def test_literature_order_by_year_regression(self):
        # order_by="year" preserves the old newest-first behaviour: 301 (2024)
        # before 300 (2000) — the inverse of the relevance order above.
        r = run(search_literature(query="powerword", order_by="year"))
        self.assertEqual([a.pmid for a in r.articles], ["301", "300"])

    def test_literature_order_by_evidence_sorts_by_tier(self):
        # Post-merge `evidence_tier` exists, so order_by="evidence" sorts by it
        # first: 301 is a meta-analysis (tier 4), 300 a plain article (tier 1), so
        # the higher-tier paper leads even though 300 is the stronger keyword (title)
        # hit — the inverse of the default relevance order. evidence_tier is surfaced.
        r = run(search_literature(query="powerword", order_by="evidence"))
        self.assertIsInstance(r, LiteratureOut)
        self.assertEqual([a.pmid for a in r.articles], ["301", "300"])
        self.assertEqual(r.articles[0].evidence_tier, 4)

    def test_literature_bad_order_by(self):
        self.assertIsInstance(
            run(search_literature(query="x", order_by="nope")), ErrorOut)

    def test_literature_sanitization_no_syntax_error(self):
        # FTS5 metacharacters ('-786 T/C', quotes) must be sanitized to a safe
        # phrase query, never raise 'fts5: syntax error'. An empty result set is
        # acceptable (no such phrase in the corpus); an ErrorOut is a failure.
        for q in ("-786 T/C", 'power "sports', "AND OR NOT", "*("):
            r = run(search_literature(query=q))
            self.assertIsInstance(r, LiteratureOut, f"query {q!r} raised")

    def test_literature_and_semantics(self):
        # Multi-term queries combine with AND: 'powerword mechanism' requires both,
        # so only 301 (whose abstract has both) matches, not 300.
        r = run(search_literature(query="powerword mechanism"))
        self.assertEqual([a.pmid for a in r.articles], ["301"])

    def test_findings_keyword_sanitization_no_syntax_error(self):
        # The SNPedia prose search uses retrieval.fts_query to sanitize FTS5
        # metacharacters. The tool should return FindingsOut even for these inputs.
        for q in ("-786 T/C", 'a "b', "AND OR"):
            r = run(query_findings(keyword=q))
            self.assertIsInstance(r, FindingsOut, f"keyword {q!r} raised")

    # ── relevance ranking: query_findings keyword membership over wikitext ──
    def test_findings_keyword_matches_wikitext_prose(self):
        # 'prosematch53576' is in rs53576's wikitext PROSE -> the carried snpedia
        # finding is retained (membership via the snpedia_fts prose index).
        f = run(query_findings(keyword="prosematch53576"))
        self.assertEqual(f.total_matches, 1)
        self.assertEqual((f.findings[0].type, f.findings[0].id),
                         ("snpedia", "rs53576"))

    def test_findings_keyword_drops_raw_json_only(self):
        # 'rawonlymarker' is ONLY a raw_json key on rs53576's page (not in the
        # wikitext) -> the prose index drops it. Under the old raw_json LIKE scan
        # this was a false-positive snpedia finding; now it is correctly absent.
        self.assertEqual(run(query_findings(keyword="rawonlymarker")).total_matches, 0)

    # ── MeSH-tag recall (mesh-enrichment): keyword also matches MeSH descriptors ──
    def test_findings_keyword_matches_mesh(self):
        # 20724662 is cited by carried rs53576 and tagged MeSH 'Social Behavior' — a
        # phrase absent from its title ('Oxytocin neuropeptide study') and abstract
        # ('vasopressin signaling'). The keyword reaches it ONLY via the MeSH leg,
        # surfacing a pmid finding anchored to the citing variant.
        f = run(query_findings(keyword="Social Behavior"))
        pmid_f = {x.id: x for x in f.findings if x.type == "pmid"}
        self.assertIn("20724662", pmid_f)
        self.assertEqual(pmid_f["20724662"].variant_id, "rs53576")

    def test_literature_keyword_matches_mesh(self):
        # 125 is full-text cached and tagged MeSH 'Hypertension' (not in its title
        # 'pagingdoc one' / abstract 'x'). The keyword matches via MeSH; a MeSH-only
        # hit carries no bm25 score.
        r = run(search_literature(query="Hypertension"))
        hit = next((a for a in r.articles if a.pmid == "125"), None)
        self.assertIsNotNone(hit, "MeSH-only paper not returned")
        self.assertIsNone(hit.score)            # matched on MeSH, not text -> no bm25

    def test_literature_text_hit_outranks_mesh_only(self):
        # 'empathy' is in 123's TITLE (text hit, scored) and is the MeSH tag on 300
        # (word absent from 300 -> MeSH-only, no score). The scored text hit must rank
        # before the MeSH-only hit.
        r = run(search_literature(query="empathy"))
        pmids = [a.pmid for a in r.articles]
        self.assertIn("123", pmids)
        self.assertIn("300", pmids)
        self.assertLess(pmids.index("123"), pmids.index("300"))
        self.assertIsNotNone(r.articles[pmids.index("123")].score)
        self.assertIsNone(r.articles[pmids.index("300")].score)

    def test_mesh_vocabulary_resource(self):
        v = json.loads(run(mesh_vocabulary_resource()))
        names = {d["descriptor"]: d for d in v["descriptors"]}
        self.assertIn("Social Behavior", names)
        self.assertEqual(names["Social Behavior"]["ui"], "D012919")
        # 'Humans' tags the most papers (20724662, 125, 301) -> first, count 3.
        self.assertEqual(v["descriptors"][0]["descriptor"], "Humans")
        self.assertEqual(names["Humans"]["n"], 3)
        self.assertEqual(v["total_descriptors"], len(v["descriptors"]))

    def test_mesh_vocabulary_resource_caps(self):
        # The full-vocabulary dump honours the response cap (most-frequent kept),
        # never a silent cut — total stays the true count.
        with budget(220):
            v = json.loads(run(mesh_vocabulary_resource()))
        self.assertTrue(v.get("truncated"))
        self.assertGreater(v["total_descriptors"], len(v["descriptors"]))

    # ── keyword as a list: items OR'd, whitespace within an item stays AND ──
    def test_findings_keyword_list_is_or(self):
        # Two items OR'd: a MeSH item ('Social Behavior' -> cited pmid 20724662) and a
        # SNPedia-prose item ('prosematch53576' -> snpedia rs53576). Both appear.
        ids = {x.id for x in
               run(query_findings(keyword=["Social Behavior", "prosematch53576"])).findings}
        self.assertIn("20724662", ids)
        self.assertIn("rs53576", ids)

    def test_findings_keyword_item_stays_and_bound(self):
        # 'social zzz' as ONE item -> social AND zzz; no descriptor has 'zzz' (and the
        # text lacks both) so 20724662 is NOT matched. As a LIST ['social','zzz'] the
        # items OR, so 'social' alone catches it via the 'Social Behavior' tag.
        one_item = {x.id for x in run(query_findings(keyword="social zzz")).findings}
        self.assertNotIn("20724662", one_item)
        two_items = {x.id for x in run(query_findings(keyword=["social", "zzz"])).findings}
        self.assertIn("20724662", two_items)

    def test_literature_query_list_is_or(self):
        # 'powerword' (300 title, 301 abstract) OR 'empathy' (123 title text, 300 MeSH).
        pmids = {a.pmid for a in
                 run(search_literature(query=["powerword", "empathy"], max_results=10)).articles}
        self.assertTrue({"300", "301", "123"} <= pmids, pmids)

    def test_literature_query_item_stays_and_bound(self):
        # One item keeps AND: only 301 has BOTH 'powerword' and 'mechanism'.
        r = run(search_literature(query=["powerword mechanism"]))
        self.assertEqual([a.pmid for a in r.articles], ["301"])

    # ── relevance ranking: graceful LIKE fallback when the FTS index is absent ──
    def test_search_fallback_without_fts_index(self):
        # With the FTS tables absent, all three paths must still return the old LIKE
        # results (no crash, no false ranking claim). Build FTS-less copies and
        # repoint the env vars at them for this test only.
        nf_pub = os.path.join(self.tmp, "pubmed_nofts.db")
        nf_snp = os.path.join(self.tmp, "snpedia_nofts.db")
        _build_pubmed(nf_pub)
        _build_snpedia(nf_snp)  # no build_search_index call -> no *_fts tables
        prev_p, prev_s = os.environ["PUBMED_DB"], os.environ["SNPEDIA_DB"]
        os.environ["PUBMED_DB"], os.environ["SNPEDIA_DB"] = nf_pub, nf_snp
        try:
            # literature: LIKE still finds the 'powerword' papers (year-desc order,
            # no bm25 score available).
            lit = run(search_literature(query="powerword"))
            self.assertIsInstance(lit, LiteratureOut)
            self.assertEqual({a.pmid for a in lit.articles}, {"300", "301"})
            self.assertIsNone(lit.articles[0].score)
            # query_findings: LIKE leg still matches the page (raw_json) + summary.
            qf = run(query_findings(keyword="oxytocin"))
            self.assertTrue(any(x.id == "rs53576" for x in qf.findings))
            # MeSH-tag recall still works without mesh_fts (token-AND LIKE fallback
            # over the mesh table): 'Social Behavior' -> cited paper 20724662.
            qm = run(query_findings(keyword="Social Behavior"))
            self.assertIn("20724662", [x.id for x in qm.findings if x.type == "pmid"])
        finally:
            os.environ["PUBMED_DB"], os.environ["SNPEDIA_DB"] = prev_p, prev_s

    # ── response-size cap (response-size-limit spec; acceptance criteria 1-8) ──
    def _lit(self, n, abstract_len=200):
        return LiteratureOut(query="q", total_matches=n, returned=n,
                             articles=[Article(pmid=str(i), title=f"t{i}", authors=[],
                                               has_fulltext=False, abstract="y" * abstract_len)
                                       for i in range(n)])

    def test_cap_measure_is_json_and_boundary_inclusive(self):
        # Criterion 1: the measure is len(model_dump_json()) and the rule is `<=`.
        out = self._lit(3, abstract_len=50)
        exact = len(out.model_dump_json())
        with budget(exact):                                   # exactly N fits
            r = cap_response(self._lit(3, abstract_len=50), {})
        self.assertFalse(r.truncated)
        self.assertEqual(r.returned, 3)
        with budget(exact - 1):                               # N-1 forces a shed
            r2 = cap_response(self._lit(3, abstract_len=50), {})
        self.assertTrue(r2.truncated)
        self.assertLess(r2.returned, 3)

    def test_cap_sheds_trailing_items_prefix_intact(self):
        # Criterion 2: shed from the END (keep the prefix, byte-for-byte) and keep
        # total_matches the true full count; returned syncs to the kept tally.
        out = self._lit(8)
        full = len(out.model_dump_json())
        with budget(full // 2):
            r = cap_response(out, {})
        self.assertTrue(r.truncated)
        self.assertEqual(r.total_matches, 8)                  # full count untouched
        self.assertTrue(0 < len(r.articles) < 8)
        self.assertEqual(r.returned, len(r.articles))
        self.assertEqual([a.pmid for a in r.articles],
                         [str(i) for i in range(len(r.articles))])  # prefix, in order
        self.assertLessEqual(len(r.model_dump_json()), full // 2)

    def test_cap_sheds_every_list_response_type(self):
        # Criterion 2 (coverage): the contract holds for every Capped list type.
        for out in (
            FindingsOut(total_matches=6, findings=[
                Finding(type="snpedia", id=f"rs{i}", content="w" * 300) for i in range(6)]),
            VariantsOut(total_matches=6, variants=[
                VariantOut(chrom="1", pos=i, ref="A", alt="T", gt="0/1") for i in range(6)]),
        ):
            full = len(out.model_dump_json())
            tot = out.total_matches
            with budget(full // 2):
                r = cap_response(out, {})
            lst = getattr(r, type(r).LIST_FIELD)
            self.assertTrue(r.truncated, type(r).__name__)
            self.assertTrue(0 < len(lst) < 6, type(r).__name__)
            self.assertEqual(r.total_matches, tot)            # truthful, not lowered
            self.assertLessEqual(len(r.model_dump_json()), full // 2)

    def test_cap_note_names_resume_offset(self):
        # Criterion 3: the note's resume point is original offset + kept (so a re-query
        # at that offset continues with no overlap and no gap).
        out = self._lit(8)
        full = len(out.model_dump_json())
        with budget(full // 2):
            r = cap_response(out, {"offset": 10})
        self.assertIn(f"offset={10 + r.returned}", r.truncation)

    def test_cap_hard_errors_on_irreducible_item(self):
        # Criterion 4: a single item bigger than the whole budget can't be returned
        # inline (no clamped half-prose) -> ErrorOut naming the by-id retrieval.
        with budget(500):
            r = cap_response(FindingsOut(total_matches=1, findings=[
                Finding(type="snpedia", id="rs1815739", content="z" * 5000)]), {})
        self.assertIsInstance(r, ErrorOut)
        self.assertEqual(r.error_type, "response_too_large")
        self.assertIn("query_findings(rsid='rs1815739')", r.suggestion)
        with budget(500):
            r2 = cap_response(LiteratureOut(query="q", total_matches=1, returned=1, articles=[
                Article(pmid="999", authors=[], has_fulltext=False, abstract="z" * 5000)]), {})
        self.assertIsInstance(r2, ErrorOut)
        self.assertIn("search_literature(pmid='999')", r2.suggestion)

    def test_by_id_fetch_is_cap_exempt(self):
        # Criterion 5: the by-id escape hatch the hard error points at returns the full
        # record even under a budget it would otherwise blow.
        with budget(10):
            r = run(search_literature(pmid="300"))            # exact PMID fetch
        self.assertIsInstance(r, LiteratureOut)
        self.assertEqual(r.returned, 1)
        self.assertFalse(r.truncated)
        self.assertGreater(len(r.model_dump_json()), 10)
        with budget(10):
            s = run(query_findings(rsid="rs53576"))           # full SNPedia finding by id
        self.assertIsInstance(s, FindingsOut)
        self.assertFalse(s.truncated)
        self.assertGreater(len(s.model_dump_json()), 10)

    def test_cap_region_resource_sheds(self):
        # Criterion 6: the one non-tool path (region) gets the same list-shed contract.
        payload = {"chrom": "1", "start": 1, "end": 100, "query_build": "GRCh37",
                   "lifted_from": None, "count": 10,
                   "variants": [{"chrom": "1", "pos": i, "rsid": None, "ref": "A",
                                 "alt": "T", "gt": "0/1", "filter": "PASS"}
                                for i in range(10)]}
        full = len(json.dumps(payload))
        capped = _cap_region(json.loads(json.dumps(payload)), full // 2)
        self.assertTrue(capped["truncated"])
        self.assertTrue(0 < len(capped["variants"]) < 10)
        self.assertEqual(capped["count"], len(capped["variants"]))
        self.assertLessEqual(len(json.dumps(capped)), full // 2)
        # A within-budget payload is untouched (no truncated/truncation keys added).
        self.assertNotIn("truncated", _cap_region({"variants": [{"x": 1}], "count": 1}, 10_000))

    def test_cap_default_leaves_normal_response_untouched(self):
        # Criterion 7: at the default 50k a normal response is unflagged (no regression).
        r = run(search_literature(query="powerword"))
        self.assertFalse(r.truncated)
        self.assertIsNone(r.truncation)

    def test_cap_env_override_caps_what_default_would_not(self):
        # Criterion 8: the limit is read from the env, not hard-coded at the call site.
        big = run(search_literature(query="powerword"))       # 2 articles, default: fine
        self.assertFalse(big.truncated)
        with budget(len(big.model_dump_json()) - 1):
            capped = run(search_literature(query="powerword"))
        self.assertTrue(capped.truncated)
        self.assertEqual([a.pmid for a in capped.articles], ["300"])  # shed the trailing 301

    # ── zero-result reformulation nudge (client steering; mesh-entry-expansion) ──
    def test_search_literature_zero_result_suggestion(self):
        miss = run(search_literature(query="zzznosuchterm"))
        self.assertEqual(miss.total_matches, 0)
        self.assertIsNotNone(miss.suggestion)
        self.assertIn("genome://mesh", miss.suggestion)
        hit = run(search_literature(query="powerword"))
        self.assertGreater(hit.total_matches, 0)
        self.assertIsNone(hit.suggestion)               # a hit gets no nudge

    def test_literature_without_full_text_names_that_cause(self):
        # The same query finds papers above. Asking for another wording would send the
        # client in circles, because no word can match while nothing is cached.
        empty = os.path.join(self.tmp, "nothing-downloaded.db")
        with closing(sqlite3.connect(empty)) as db, db:
            db.execute("CREATE TABLE fulltext (pmid TEXT, pmcid TEXT, status TEXT)")
            db.execute("INSERT INTO fulltext VALUES ('300','PMC300','not_open_access')")
        for manifest in (empty, os.path.join(self.tmp, "missing.db")):
            with self.subTest(manifest=manifest), \
                    mock.patch.dict(os.environ, FULLTEXT_MANIFEST=manifest):
                miss = run(search_literature(query="powerword"))
                self.assertEqual((miss.total_matches, miss.articles), (0, []))
                self.assertIn("No full text is cached", miss.suggestion)
                self.assertNotIn("MeSH", miss.suggestion)

    def test_query_findings_zero_result_suggestion(self):
        miss = run(query_findings(keyword="zzznosuchterm"))
        self.assertEqual(miss.total_matches, 0)
        self.assertIsNotNone(miss.suggestion)
        hit = run(query_findings(keyword="prosematch53576"))
        self.assertGreater(hit.total_matches, 0)
        self.assertIsNone(hit.suggestion)


class GenosetEvalTests(unittest.TestCase):
    """Unit tests for the genoset criteria parser + evaluator (no DB), covering the
    atom types, boolean combinators, orientation handling, nesting and edge cases."""

    def _fires(self, criteria, alleles, orient=None, gcrit=None):
        from mcp_server.findings import _gs_fires
        g = {"gs1": criteria}
        if gcrit:
            g.update(gcrit)
        return _gs_fires("gs1", alleles, orient or {}, g, {}, set())

    def test_genotype_atom_and(self):
        self.assertTrue(self._fires("and(rs1(C;C), rs2(A;G))",
                                    {"rs1": ["C", "C"], "rs2": ["A", "G"]}))
        self.assertFalse(self._fires("and(rs1(C;C), rs2(A;G))",
                                     {"rs1": ["C", "T"], "rs2": ["A", "G"]}))

    def test_or_and_not(self):
        self.assertTrue(self._fires("or(rs1(C;C), rs1(C;T))", {"rs1": ["C", "T"]}))
        self.assertTrue(self._fires("not(rs1(C;C))", {"rs1": ["C", "T"]}))
        self.assertFalse(self._fires("not(rs1(C;C))", {"rs1": ["C", "C"]}))

    def test_allele_atom(self):
        self.assertTrue(self._fires("or(rs1(G))", {"rs1": ["A", "G"]}))
        self.assertFalse(self._fires("or(rs1(T))", {"rs1": ["A", "G"]}))

    def test_orientation_minus_complements(self):
        # SNPedia 'minus' (A;A) complements to plus (T;T) == the user's genotype.
        self.assertTrue(self._fires("and(rs1(A;A))", {"rs1": ["T", "T"]}, {"rs1": "minus"}))
        self.assertTrue(self._fires("or(rs1(A))", {"rs1": ["T", "T"]}, {"rs1": "minus"}))
        self.assertFalse(self._fires("and(rs1(A;A))", {"rs1": ["T", "T"]}, {"rs1": "plus"}))

    def test_atleast(self):
        # atleast(N, ...) fires when >= N of the listed atoms are true.
        crit = "atleast(2, rs1(A), rs2(A), rs3(A))"
        self.assertTrue(self._fires(crit, {"rs1": ["A", "C"], "rs2": ["A", "G"]}))   # 2
        self.assertFalse(self._fires(crit, {"rs1": ["A", "C"]}))                     # 1
        self.assertTrue(self._fires(crit, {"rs1": ["A", "A"], "rs2": ["A", "T"],
                                           "rs3": ["A", "G"]}))                      # 3

    def test_nested_genoset(self):
        self.assertTrue(self._fires("and(gs2, not(gs3))", {"rs1": ["C", "C"]},
                                    gcrit={"gs2": "rs1(C;C)", "gs3": "rs1(A;A)"}))

    def test_reference_cycle_is_not_fired(self):
        # gs1 -> gs2 -> gs1: a cycle resolves to not-fired, never recurses forever.
        self.assertFalse(self._fires("gs2", {}, gcrit={"gs2": "gs1"}))

    def test_missing_genotype_is_false(self):
        self.assertFalse(self._fires("rs1(C;C)", {}))   # rsID absent from the genome

    def test_whitespace_and_trailing_commas(self):
        self.assertTrue(self._fires(
            " and(\n  rs1(C;C),\n  or(rs2(A), rs2(G)),\n  )",
            {"rs1": ["C", "C"], "rs2": ["A", "T"]}))


class AncestryTests(unittest.TestCase):
    """Unit tests for the ancestry scorer + the pop-freq build parser (no DB)."""

    def test_plus_genotype_orientation_and_sort(self):
        import build_pop_freq as b
        self.assertEqual(b._plus_genotype("(C;T)", "plus"), "C;T")
        self.assertEqual(b._plus_genotype("(C;T)", "minus"), "A;G")  # C->G, T->A, sorted
        self.assertEqual(b._plus_genotype("(G;G)", "plus"), "G;G")

    def test_parse_block_drops_zero_rows(self):
        import build_pop_freq as b
        body = ("| geno1=(C;C)\n| geno2=(C;T)\n| geno3=(T;T)\n"
                "| CEU | 20.0 | 50.0 | 30.0\n| YRI | 0.0 | 0.0 | 0.0\n"
                "| JPT | 10 | 40 | 50\n")
        labels, pops = b._parse_block(body)
        self.assertEqual(labels, ["(C;C)", "(C;T)", "(T;T)"])
        self.assertEqual(pops["CEU"], [0.2, 0.5, 0.3])
        self.assertEqual(pops["JPT"], [0.1, 0.4, 0.5])
        self.assertNotIn("YRI", pops)            # all-zero -> no data -> dropped

    def test_score_ancestry_picks_top(self):
        from mcp_server.ancestry_inference import score_ancestry
        freq, user = {}, {}
        for i in range(25):                       # >= the marker floor, EUR-favouring
            rs = f"rs{1000 + i}"
            freq[rs] = {"A;G": {"EUR": 0.6, "AFR": 0.02, "AMR": 0.05,
                                "EAS": 0.03, "SAS": 0.04}}
            user[rs] = "A;G"
        a = score_ancestry(user, freq)
        self.assertEqual(a.superpopulation, "EUR")
        self.assertGreater(a.confidence, 0.9)
        self.assertEqual(a.markers_used, 25)

    def test_score_ancestry_uncertain_below_floor(self):
        from mcp_server.ancestry_inference import score_ancestry
        freq = {"rs1": {"A;G": {p: 0.2 for p in
                                ("AFR", "AMR", "EAS", "EUR", "SAS")}}}
        a = score_ancestry({"rs1": "A;G"}, freq)
        self.assertIsNone(a.superpopulation)      # 1 marker < floor
        self.assertEqual(a.markers_used, 1)

    def test_score_ancestry_skips_partial_coverage(self):
        from mcp_server.ancestry_inference import score_ancestry
        # a marker without data for all five superpops can't be compared -> skipped
        a = score_ancestry({"rs1": "A;G"}, {"rs1": {"A;G": {"EUR": 0.5}}})
        self.assertEqual(a.markers_used, 0)


if __name__ == "__main__":
    unittest.main()
