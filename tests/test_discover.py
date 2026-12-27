"""Hermetic tests for the `discover` tool + insight envelope (insight-discover spec).

Self-contained: builds its own fixture DBs in a temp dir and points the server at them
via GENOME_DB / SNPEDIA_DB / PUBMED_DB / PRS_DB / GWAS_DB. Every class sets ALL FIVE
variables explicitly (an intentionally absent source points at a nonexistent path: config
falls back to data/*.db when a variable is unset) and restores them afterwards. Never imports
from test_tools (the two run modes `unittest discover -s tests` and
`python -m unittest tests.test_discover` resolve that import differently).
"""

from __future__ import annotations

import ast
import asyncio
import json
import os
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import contextmanager
from unittest import mock

from tests.prs_oracle import observed_panel
import build_prs_models
import build_prs_precomputed
import build_pubtypes
from tests.test_variant_identity import CATALOG_SCHEMA
from tests.interface_contract import next_args
from mcp_server import finding_evidence, findings, rarity
from mcp_server import call_quality, trait_rules
from mcp_server import discovery, discovery_ranking, scoring, usage
from mcp_server.polygenic_scores import PERF_MISSING_NOTE
from mcp_server.app import mcp
from mcp_server.schemas import (CallQuality, DiscoverOut, ErrorOut, Evidence, Finding,
                                FindingsOut, Insight, LiteratureOut, PrsOut, Rarity)
from mcp_server.tools import (discover, polygenic_scores, query_findings,
                              search_literature)

_ENV_KEYS = ("GENOME_DB", "SNPEDIA_DB", "PUBMED_DB", "PRS_DB", "GWAS_DB")


def run(coro):
    return asyncio.run(coro)


@contextmanager
def budget(n):
    """Temporarily set the response-size cap so a test can force the shedding branch."""
    key, prev = "GENOSCOPE_MAX_RESPONSE_CHARS", os.environ.get("GENOSCOPE_MAX_RESPONSE_CHARS")
    os.environ[key] = str(n)
    try:
        yield
    finally:
        if prev is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = prev


@contextmanager
def use(paths):
    """Point all five data sources at `paths` (a dict from build_world), restoring after."""
    prev = {k: os.environ.get(k) for k in _ENV_KEYS}
    os.environ.update({"GENOME_DB": paths["genome"], "SNPEDIA_DB": paths["snpedia"],
                       "PUBMED_DB": paths["pubmed"], "PRS_DB": paths["prs"],
                       "GWAS_DB": paths["gwas"]})
    try:
        yield
    finally:
        for k, v in prev.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


# ─── fixture world ───────────────────────────────────────────────────────────
def _pubtype_xml(*pub_types):
    items = "".join(f"<PublicationType>{p}</PublicationType>" for p in pub_types)
    return ("<PubmedArticle><MedlineCitation><Article>"
            f"<PublicationTypeList>{items}</PublicationTypeList>"
            "</Article></MedlineCitation></PubmedArticle>")


# (rsid, chrom, pos, ref, alt, gt, dp, gq)
_GENOME_ROWS = [
    ("rs101", "1", 1010, "A", "G", "0/1", 40, 99),    # A;G rare, meta-analysis-cited
    ("rs102", "1", 1020, "C", "T", "0/1", 35, 80),    # C;T common, high magnitude, Bad
    ("rs103", "1", 1030, "A", "C", "0/1", 30, 70),    # A;C rare but only a review cited
    ("rs104", "1", 1040, "G", "T", "0/1", 30, 70),    # G;T stored with freq 0.0
    ("rs105", "4", 1050, "C", "G", "1/1", 30, 70),    # G;G, no pop_freq rows, no gene
    # ACTN3 R577X: the genome carries the co-located rsID, SNPedia keys rs1815739.
    ("rs1857733425", "11", 66328095, "T", "C", "0/1", 40, 99),
    ("rs106", "2", 1060, "A", "C", "0/1", 4, 99),     # low depth -> low_confidence
    ("rs107", "2", 1070, "G", "A", "0/1", None, None),  # unknown depth/quality
    ("rs201", "6", 32000000, "A", "G", "1/1", 40, 99),  # LD-block trio: G;G
    ("rs202", "6", 32500000, "C", "T", "1/1", 40, 99),  # T;T
    ("rs203", "6", 32800000, "A", "G", "1/1", 40, 99),  # G;G
    ("rs108", "3", 1080, "A", "G", "0/1", 40, 99),    # cites a NULL-tier corpus row
    ("rs109", "3", 1090, "C", "T", "0/1", 40, 99),    # cites only retracted papers
    ("rs110", "3", 1100, "A", "G", "0/1", 40, 99),    # cites a paper not in the corpus
    ("rs111", "3", 1110, "A", "G", "0/1", 40, 99),    # cites nothing
]
# (rsid, a1, a2, magnitude, repute, summary, gene)
_ATTRS = [
    ("rs101", "A", "G", 2.0, "Good", "rare good thing", "GENA"),
    ("rs102", "C", "T", 4.0, "Bad", "common bad thing", "GENB"),
    ("rs103", "A", "C", 3.0, "Bad", "rare but weakly cited", "GENC"),
    ("rs104", "G", "T", 2.5, "Good", "frequency stored as zero", "GEND"),
    ("rs105", "G", "G", 2.0, "Good", "not in the population table", None),
    ("rs1815739", "C", "T", 2.1, "Good", "ACTN3 R577X heterozygote", "ACTN3"),
    ("rs106", "A", "C", 2.2, "Good", "low depth call", "GENF"),
    ("rs107", "A", "G", 1.5, "Good", "no depth info", "GENG"),
    ("rs201", "G", "G", 1.5, "Good", "block member A", "GENH1"),
    ("rs202", "T", "T", 3.0, "Good", "block member B", "GENH2"),
    ("rs203", "G", "G", 5.0, "Good", "block member C", "GENH3"),
    ("rs108", "A", "G", 1.5, "Good", "null tier citation", "GENI"),
    ("rs109", "C", "T", 1.5, "Good", "retracted only", "GENJ"),
    ("rs110", "A", "G", 1.5, "Good", "cites absent paper", "GENK"),
    ("rs111", "A", "G", 1.5, "Good", "cites nothing", "GENL"),
]
# rsid -> cited PMIDs (SNPedia page 'Rs<digits>')
_CITES = {
    "rs101": ["999", "1001", "1003", "1004", "1002", "1099"],
    "rs102": ["1002"], "rs103": ["1006"], "rs104": ["1002"], "rs105": ["1003"],
    "rs1815739": ["1004"], "rs106": ["1001"], "rs107": ["1001"],
    "rs201": ["1001"], "rs202": ["1002"], "rs203": ["1006"],
    "rs108": ["1010"], "rs109": ["1007", "1008"], "rs110": ["1099"],
}
# EUR genotype frequency per (rsid, genotype label); rs104 stores freq 0.0 for its label
_EUR_FREQ = {
    "rs101": {"A;G": 0.02}, "rs102": {"C;T": 0.40}, "rs103": {"A;C": 0.04},
    "rs104": {"G;T": 0.0, "G;G": 0.6, "T;T": 0.4},
    "rs1815739": {"C;T": 0.03}, "rs106": {"A;C": 0.01}, "rs107": {"A;G": 0.03},
}
_GENOSETS = [   # (id, magnitude, repute, summary, criteria, cited pmids)
    ("gs1", 3.0, "Good", "gs one good", "rs101(A;G)", ["1005"]),
    ("gs2", 2.0, "Good", None, "rs105(G;G)", []),
    ("gs3", 2.5, "Bad", "gs three bad", "rs102(C;T)", ["1005"]),
]
# (pmid, publication types) -> tiers 4,3,4,4,3,2,4r,4r,4 via build_pubtypes
_ARTICLES = [
    ("999", ["Meta-Analysis"]), ("1001", ["Meta-Analysis"]),
    ("1002", ["Randomized Controlled Trial"]), ("1003", ["Systematic Review"]),
    ("1004", ["Meta-Analysis"]), ("1005", ["Comparative Study"]),
    ("1006", ["Review"]), ("1007", ["Meta-Analysis", "Retracted Publication"]),
    ("1008", ["Meta-Analysis", "Retracted Publication"]),
]


def _build_genome(path, dpgq=True):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
        INSERT INTO meta VALUES ('build', 'GRCh37');
        CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
            rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
            dp INTEGER, gq INTEGER, info TEXT);
        CREATE INDEX idx_pos ON variants(chrom,pos);
    """)
    c.executescript(CATALOG_SCHEMA)
    records = [(chrom, pos, rsid, ref, alt, gt, dp, gq)
               for rsid, chrom, pos, ref, alt, gt, dp, gq in _GENOME_ROWS]
    # Ancestry markers and the PRS sites used in _build_snpedia and _build_prs.
    records.extend(("15", 100+i, f"rs880{i:02d}", "A", "G", "0/1", 40, 99) for i in range(20))
    records.extend(("19", pos, f"rs881{pos}", "A", "G", "1/1", 40, 99)
                   for pos in [1000] + list(range(2001, 2010)))
    records.append(("19", 3000, "rs8813000", "A", "T", "0/0", 40, 99))
    c.executemany("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                  "VALUES (?,?,?,?,?,60,'PASS',?,?,?)", records)
    if not dpgq:
        c.execute("UPDATE variants SET dp=NULL, gq=NULL")
    c.execute("INSERT INTO meta VALUES ('total_variants',?)", (str(len(records)),))
    c.commit(); c.close()


def _build_snpedia(path, pop_freq=True, citation_tables=True, huge_genoset=False,
                   n_markers=20):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE genotype_attrs (rsid TEXT, allele1 TEXT, allele2 TEXT,
            magnitude REAL, repute TEXT, summary TEXT, orientation TEXT);
        CREATE TABLE gene_lookup (rsid TEXT PRIMARY KEY, gene TEXT);
        CREATE TABLE snpedia_loci (rsid TEXT, chrom TEXT, pos INTEGER, ref TEXT,
            alt TEXT, PRIMARY KEY(rsid,chrom,pos,ref,alt));
        CREATE TABLE ld_blocks (chrom TEXT, start INTEGER, end INTEGER, block_id INTEGER,
            population TEXT, PRIMARY KEY(chrom,start,population));
        CREATE TABLE genoset_attrs (genoset TEXT PRIMARY KEY, magnitude REAL,
            repute TEXT, summary TEXT, criteria TEXT);
    """)
    c.execute("INSERT INTO ld_blocks VALUES ('6',31000000,33500000,1,'EUR')")
    c.execute("INSERT INTO snpedia_loci VALUES ('rs1815739','11',66328095,'T','C')")
    for rsid, a1, a2, mag, rep, summ, gene in _ATTRS:
        c.execute("INSERT INTO genotype_attrs VALUES (?,?,?,?,?,?,'plus')",
                  (rsid, a1, a2, mag, rep, summ))
        if gene:
            c.execute("INSERT OR IGNORE INTO gene_lookup VALUES (?,?)", (rsid, gene))
    gsets = list(_GENOSETS)
    if huge_genoset:
        gsets.append(("gs4", 100.0, "Good", "gs four huge", "rs102(C;T)", []))
    for gs, mag, rep, summ, crit, _ in gsets:
        c.execute("INSERT INTO genoset_attrs VALUES (?,?,?,?,?)", (gs, mag, rep, summ, crit))
    if citation_tables:
        c.executescript("""
            CREATE TABLE snpedia_pages (page_id INTEGER, title TEXT, fetched_at TEXT,
                raw_json TEXT);
            CREATE TABLE snpedia_references (page_id INTEGER, pmid TEXT);
        """)
        pid = 1
        for rsid, pmids in _CITES.items():
            c.execute("INSERT INTO snpedia_pages VALUES (?,?,?,?)",
                      (pid, f"Rs{rsid[2:]}", "2025-01-01",
                       json.dumps({"revisions": [{"*": f"page of {rsid}"}]})))
            for p in pmids:
                c.execute("INSERT INTO snpedia_references VALUES (?,?)", (pid, p))
            pid += 1
        for gs, _m, _r, _s, _c, pmids in gsets:
            c.execute("INSERT INTO snpedia_pages VALUES (?,?,?,?)",
                      (pid, f"Gs{gs[2:]}", "2025-01-01",
                       json.dumps({"revisions": [{"*": f"page of {gs}"}]})))
            for p in pmids:
                c.execute("INSERT INTO snpedia_references VALUES (?,?)", (pid, p))
            pid += 1
    if pop_freq:
        c.execute("CREATE TABLE pop_freq (rsid TEXT, population TEXT, genotype TEXT, "
                  "freq REAL, PRIMARY KEY (rsid, population, genotype))")
        for rsid, labels in _EUR_FREQ.items():
            for label, f in labels.items():
                c.execute("INSERT INTO pop_freq VALUES (?,?,?,?)", (rsid, "EUR", label, f))
        # markers: the user's A;G label is common in EUR, rare elsewhere -> EUR inferred
        for i in range(n_markers):
            for pop in ("AFR", "AMR", "EAS", "EUR", "SAS"):
                c.execute("INSERT INTO pop_freq VALUES (?,?,?,?)",
                          (f"rs880{i:02d}", pop, "A;G", 0.6 if pop == "EUR" else 0.05))
        # an unusable 20th marker: only EUR rows -> not "full" -> not counted (19 used)
        if n_markers == 19:
            c.execute("INSERT INTO pop_freq VALUES ('rs88019','EUR','A;G',0.6)")
    c.commit(); c.close()


def _build_pubmed(path, tiers=True, retracted_col=True):
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE articles (pmid TEXT PRIMARY KEY, title TEXT, abstract TEXT,
            journal TEXT, year INTEGER, doi TEXT, pmcid TEXT, raw_xml TEXT,
            evidence_tier INTEGER, retracted INTEGER);
        CREATE TABLE authors (pmid TEXT, ord INTEGER, last_name TEXT, initials TEXT);
    """)
    for pmid, types in _ARTICLES:
        c.execute("INSERT INTO articles(pmid,title,abstract,journal,year,doi,pmcid,raw_xml) "
                  "VALUES (?,?,?,?,?,?,?,?)",
                  (pmid, f"paper {pmid}", f"abstract of {pmid} zebrafishword", "J Test",
                   2020, None, None, _pubtype_xml(*types)))
    if not tiers:
        c.execute("ALTER TABLE articles DROP COLUMN evidence_tier")
        c.execute("ALTER TABLE articles DROP COLUMN retracted")
    c.commit(); c.close()
    if tiers:
        build_pubtypes.build(path)
        c = sqlite3.connect(path)
        # A row added AFTER the build has NULL tier/retracted while the columns exist
        # (spec §4 NULL handling); the build itself never writes NULL.
        c.execute("INSERT INTO articles(pmid,title,abstract,journal,year) "
                  "VALUES ('1010','null tier paper','abstract','J Test',2021)")
        c.commit(); c.close()
        if not retracted_col:   # evidence_tier present, retracted absent
            c = sqlite3.connect(path)
            c.execute("ALTER TABLE articles DROP COLUMN retracted")
            c.commit(); c.close()


def _pct_raw(pct):
    """Raw score that lands at percentile `pct` on the 0..999 lattice (n=1000)."""
    if pct >= 100:
        return 2000.0
    if pct <= 0:
        return -1.0
    return round(pct * 10) - 0.5


# id, trait_reported, trait_efo, EUR percentile, kind, panels, n_models, variants_number
def _spec(sid, rep, efo, pct, kind="normal", afr=False, n_models=1, total=1):
    return dict(id=sid, rep=rep, efo=efo, pct=pct, kind=kind, afr=afr,
                n_models=n_models, total=total)


_BULK = [_spec(f"PGS{100 + i}", "Bulk trait", "EFO_BULK", 2 if i == 0 else 50)
         for i in range(30)]
_PRS_FULL = [
    _spec("PGS001", "Trait One", "EFO_1", 50), _spec("PGS002", "Trait One", "EFO_1", 99),
    _spec("PGS010", None, "B, A", 97), _spec("PGS011", None, "A,B", 40),
    _spec("PGS012", "Trait AC", "A,C", 50),
    _spec("PGS015", "Multi trait", "EFO_X,EFO_Y", 96),
    _spec("PGS016", "Multi trait", "EFO_Y, EFO_X", 10),
    _spec("PGS020", "Trait Twenty", "EFO_20", 3, kind="pal", total=2),
    _spec("PGS030", "Trait Thirty", "EFO_30", 100), _spec("PGS031", "Trait Thirtyone", "EFO_31", 0),
    _spec("PGS032", "Trait Thirtytwo", "EFO_32", 99.9),
    _spec("PGS040", "Trait Forty", "EFO_40", 4, n_models=9, total=10),
    _spec("PGS050", "Trait Fifty", "EFO_50", 100, kind="homref", total=10),
    _spec("PGS060", "Trait Sixty", "EFO_60", 50, kind="nodist"),
    *[_spec(f"PGS07{i}", f"Trait Seventy {i}", f"EFO_7{i}", 50) for i in range(4)],
    _spec("PGS080", "Trait Eighty", "EFO_80", 97, afr=True),
    _spec("PGS090", "Trait Ninety", "EFO_90", 3, afr=True, n_models=9, total=10),
    *_BULK,
]
_PRS_MINI = [_spec("PGS030", "Trait Thirty", "EFO_30", 100),
             _spec("PGS031", "Trait Thirtyone", "EFO_31", 0),
             _spec("PGS070", "Trait Seventy", "EFO_70", 50)]


def _build_prs(path, specs, stamped=True):
    c = sqlite3.connect(path)
    build_prs_models.create_schema(c)
    # The distributions below stand for ones a current `build_prs_distributions --fill-eaf`
    # wrote, so stamp prs_meta the way that run does ([[prs-scoring]] "Version gate"). An
    # unstamped prs.db means "built by older scoring code": the tool then withholds every
    # percentile with a `reference_distribution_outdated` caveat, which would leave this
    # world with no scored insight at all rather than the deck these tests are about.
    # `stamped=False` builds that older-prs.db world on purpose (the state of a deployed
    # prs.db that has not been rebuilt yet) — stamped HERE rather than by a later UPDATE,
    # because config.catalog_sig is "size:mtime" at second resolution, so writing to
    # prs.db after the precompute may or may not stale it.
    if stamped:
        c.execute("INSERT OR REPLACE INTO prs_meta VALUES ('distributions_version', ?)",
                  (str(scoring.SCORING_VERSION),))
    for s in specs:
        c.execute("INSERT INTO prs_scores VALUES (?,?,?,?,?,?,?)",
                  (s["id"], s["rep"], s["efo"], "beta", s["total"], "GRCh37", None))
        raw = _pct_raw(s["pct"])
        if s["kind"] == "pal":
            # a palindromic site (A/T, genome A/A, ref NULL) + an ordinary G/G site
            c.execute("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)",
                      (s["id"], "19", 1000, "G", "A", raw / 4, 0.1, "A"))
            c.execute("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)",
                      (s["id"], "19", 3000, "A", "T", raw / 4, 0.1, None))
        elif s["kind"] == "homref":
            # Nine observed G/G calls carry zero effect A. One residual
            # assumption drives this extreme at exactly 90% support.
            c.executemany("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)",
                          [(s["id"], "19", pos, "A", "G", 1, 0.1, "A")
                           for pos in range(2001, 2010)])
            c.execute("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)",
                      (s["id"], "19", 4000, "C", "T", raw / 2, 0.1, "C"))
        elif s["n_models"] > 1:
            for pos in range(2001, 2001 + s["n_models"]):
                c.execute("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)",
                          (s["id"], "19", pos, "G", "A", raw / (2 * s["n_models"]), 0.1, "A"))
            # These are stable low-coverage controls. Keep the final weight
            # mapped and unresolved so every possible dosage preserves rank.
            if s["id"] in ("PGS040", "PGS090"):
                c.execute("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)",
                          (s["id"], "19", 4000, "G", "A", 0.0, 0.1, "A"))
        else:
            c.execute("INSERT INTO prs_models VALUES (?,?,?,?,?,?,?,?)",
                      (s["id"], "19", 1000, "G", "A", raw / 2, 0.1, "A"))
        if s["kind"] != "nodist":
            c.execute("INSERT INTO prs_distributions VALUES (?,?,?,?,?)",
                      (s["id"], "EUR", observed_panel(list(range(1000))), "1000G", 1000))
            if s["afr"]:   # the larger panel: without population= it is the default
                c.execute("INSERT INTO prs_distributions VALUES (?,?,?,?,?)",
                          (s["id"], "AFR", observed_panel(list(range(2000))), "1000G", 2000))
    c.commit(); c.close()


def build_gwas_mirror(path, pairs, *, release="2026-12-08", aliases=(), meta=True):
    """A tiny data/gwas.db in the shape build_gwas.py writes (claim-evidence spec §1.2).
    `pairs`: (rsid, efo_id, trait, n_pmids, best_mlog, best_p). `aliases`: (alias, rsid).
    `meta=False` leaves gwas_meta without the `release` key, the 'unreadable' case."""
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE gwas_assoc(rsid TEXT NOT NULL, efo_id TEXT NOT NULL, trait TEXT
            NOT NULL, n_pmids INTEGER NOT NULL, best_mlog REAL NOT NULL,
            best_p TEXT NOT NULL, PRIMARY KEY (rsid, efo_id)) WITHOUT ROWID;
        CREATE TABLE gwas_rsid_alias(alias TEXT PRIMARY KEY, rsid TEXT NOT NULL)
            WITHOUT ROWID;
        CREATE TABLE gwas_meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
    """)
    c.executemany("INSERT INTO gwas_assoc VALUES (?,?,?,?,?,?)", pairs)
    c.executemany("INSERT INTO gwas_rsid_alias VALUES (?,?)", aliases)
    if meta:
        c.execute("INSERT INTO gwas_meta VALUES ('release',?)", (release,))
    c.commit(); c.close()


def build_world(d, *, pop_freq=True, citation_tables=True, pubmed="full", snpedia=True,
                dpgq=True, prs=None, precompute=True, huge_genoset=False, n_markers=20,
                gwas=None, gwas_kwargs=None, prs_stamped=True):
    """Build fixture DBs under `d`; returns the five paths. `pubmed`: 'full' | 'no_tier'
    (no evidence_tier/retracted columns) | 'no_retracted' | 'absent'. `prs`: a spec list
    or None (prs.db absent). `prs_stamped=False` leaves prs_meta unstamped, the state of a
    deployed prs.db built by older scoring code (percentiles withheld). `gwas`: a list of
    pair tuples for build_gwas_mirror, or None (gwas.db absent — the default, so no test
    depends on a mirror it did not ask for, and none can silently read the repo's own
    data/gwas.db)."""
    os.makedirs(d, exist_ok=True)
    paths = {k: os.path.join(d, f"{k}.db")
             for k in ("genome", "snpedia", "pubmed", "prs", "gwas")}
    _build_genome(paths["genome"], dpgq=dpgq)
    if gwas is not None:
        build_gwas_mirror(paths["gwas"], gwas, **(gwas_kwargs or {}))
    if snpedia:
        _build_snpedia(paths["snpedia"], pop_freq, citation_tables, huge_genoset, n_markers)
    if pubmed != "absent":
        _build_pubmed(paths["pubmed"], tiers=pubmed != "no_tier",
                      retracted_col=pubmed != "no_retracted")
    if prs is not None:
        _build_prs(paths["prs"], prs, stamped=prs_stamped)
        if precompute:
            build_prs_precomputed.main(["--genome", paths["genome"], "--prs", paths["prs"]])
    return paths


class _WorldCase(unittest.TestCase):
    """Base: build one world per class (kwargs in `world_kwargs`) and point env at it."""
    world_kwargs: dict = {}

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"), **cls.world_kwargs)
        cls._prev = {k: os.environ.get(k) for k in _ENV_KEYS}
        os.environ.update({"GENOME_DB": cls.paths["genome"],
                           "SNPEDIA_DB": cls.paths["snpedia"],
                           "PUBMED_DB": cls.paths["pubmed"], "PRS_DB": cls.paths["prs"],
                           "GWAS_DB": cls.paths["gwas"]})

    @classmethod
    def tearDownClass(cls):
        for k, v in cls._prev.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def ids(self, out):
        return [i.id for i in out.insights]

    def by_id(self, out, id_):
        return next(i for i in out.insights if i.id == id_)


# ─── §6 regression guards for the _query_findings extraction ─────────────────
class CarriedGenotypesRegressionTests(_WorldCase):
    world_kwargs = {"huge_genoset": True}

    def test_genosets_qualify_independently_of_single_site_candidates(self):
        """A rule's magnitude is independent of every single-site annotation.
        A site-filtered query still excludes multi-site rules."""
        self.assertEqual([g.id for g in findings.genoset_findings(99, None, None, None)],
                         ["gs4"])
        out = run(query_findings(min_magnitude=99))
        self.assertEqual([f.id for f in out.findings], ["gs4"])
        for filters in ({"chrom": "1"}, {"gene": "GENA"}, {"rsid": "rs102"},
                        {"repute": "Bad"}, {"keyword": "unrelated"}):
            with self.subTest(filters=filters):
                out = run(query_findings(min_magnitude=99, **filters))
                self.assertEqual((out.total_matches, out.findings), (0, []))

    def test_keyword_split_still_snpedia_plus_pmid(self):
        """kw_snpedia is computed by _query_findings itself after the helper: an own-
        annotation match stays a snpedia finding, a cited-abstract match a pmid one."""
        out = run(query_findings(keyword=["rare good thing", "zebrafishword"],
                                 limit=100))
        types = {(f.type, f.id) for f in out.findings}
        self.assertIn(("snpedia", "rs101"), types)
        self.assertIn(("pmid", "1001"), types)
        self.assertNotIn(("snpedia", "rs102"), types)   # annotation does not match

    def test_output_models_gain_no_fields(self):
        """Call confidence reaches findings only as the nested `call` (same model as
        discover's), not as flat dp/gq fields (api-upgrades Part 3)."""
        self.assertNotIn("dp", Finding.model_fields)
        self.assertNotIn("gq", Finding.model_fields)
        self.assertIn("call", Finding.model_fields)
        self.assertEqual(set(FindingsOut.model_fields),
                         {"truncated", "truncation", "more_results", "total_matches",
                          "findings", "clumped", "retracted_excluded", "suggestion",
                          "next"})

    def test_pairs_carry_the_matched_genome_row_by_position(self):
        """The helper hands back the genome row that matched (ACTN3 keyed rs1857733425
        in the genome, rs1815739 in SNPedia), so dp/gq come from that exact row."""
        pairs, _blocks, n = findings.carried_genotypes("rs1815739", None, None, None,
                                                     None, None)
        self.assertEqual(n, 1)
        (f, row), = pairs
        self.assertEqual((f.id, row["rsid"], row["dp"], row["gq"]),
                         ("rs1815739", "rs1857733425", 40, 99))


# ─── pure helpers ────────────────────────────────────────────────────────────
class PureHelperTests(unittest.TestCase):
    def test_rarity_phrase_examples(self):
        f = rarity.rarity_phrase
        self.assertEqual(f(0.025, "EUR"), "about 1 in 40 people of EUR ancestry")
        self.assertEqual(f(0.6, "EUR"), "about 60% of people of EUR ancestry")
        # 1/0.08 = 12.5 exactly -> half-up 13. Decimal(0.08) (a float) would give 12.4999.
        self.assertEqual(f(0.08, "EUR"), "about 1 in 13 people of EUR ancestry")
        self.assertEqual(f(0.0037, "EUR"), "about 1 in 270 people of EUR ancestry")
        # plain digits, no thousands separator
        self.assertEqual(f(0.00037, "EUR"), "about 1 in 2700 people of EUR ancestry")
        self.assertEqual(f(0.1, "EUR"), "about 10% of people of EUR ancestry")
        self.assertEqual(f(0.099, "EUR"), "about 1 in 10 people of EUR ancestry")
        self.assertEqual(f(0.4, "EUR"), "about 40% of people of EUR ancestry")
        # half-up, not banker's rounding (round(12.5) == 12)
        self.assertEqual(f(0.125, "EUR"), "about 13% of people of EUR ancestry")

    def test_rarity_phrase_never_called_with_nonpositive_freq(self):
        """freq <= 0 would divide by zero; the contract is that callers never pass it."""
        for bad in (0, 0.0, -0.1):
            with self.assertRaises(ValueError):
                rarity.rarity_phrase(bad, "EUR")

    def test_prs_rarity_phrase(self):
        f = rarity.prs_rarity_phrase
        self.assertEqual(f(0.0, "EUR"), "lower than about 100% of EUR reference individuals")
        self.assertEqual(f(50.0, "EUR"), "higher than about 50% of EUR reference individuals")
        self.assertEqual(f(100.0, "EUR"),
                         "higher than about 100% of EUR reference individuals")
        self.assertEqual(f(97.5, "AFR"), "higher than about 98% of AFR reference individuals")

    def test_titles(self):
        t = discovery._genotype_title
        self.assertEqual(t("ACTN3", "rs1815739", "(C;T)", "sprint"), "ACTN3 (C;T): sprint")
        self.assertEqual(t(None, "rs1815739", "(C;T)", "sprint"), "rs1815739 (C;T): sprint")
        self.assertEqual(t("ACTN3", "rs1815739", "(C;T)", None), "ACTN3 (C;T)")
        self.assertEqual(t("ACTN3", "rs1815739", "(C;T)", ""), "ACTN3 (C;T)")
        self.assertEqual(t(None, "rs1815739", "(C;T)", None), "rs1815739 (C;T)")
        self.assertEqual(discovery._genoset_title("a summary", "gs123"), "a summary")
        self.assertEqual(discovery._genoset_title(None, "gs123"), "gs123")
        self.assertEqual(discovery._genoset_title("", "gs123"), "gs123")
        self.assertEqual(discovery._prs_title("Height", "EFO_1", "PGS1"), "Height")
        self.assertEqual(discovery._prs_title(None, "EFO_1", "PGS1"), "EFO_1")
        self.assertEqual(discovery._prs_title(None, None, "PGS1"), "PGS1")

    def test_why_per_lens(self):
        w = discovery._why
        self.assertEqual(
            w("surprising", kind="genotype", magnitude=2.0, pop="EUR",
              rarity_phrase="about 1 in 50 people of EUR ancestry"),
            "Rare in EUR ancestry (about 1 in 50 people of EUR ancestry); "
            "SNPedia magnitude 2.")
        self.assertEqual(w("good_news", kind="genotype", magnitude=2.5),
                         "SNPedia rates this genotype Good (magnitude 2.5).")
        self.assertEqual(w("good_news", kind="genoset", magnitude=3.0),
                         "SNPedia rates this genotype combination Good (magnitude 3).")
        self.assertEqual(w("risks", kind="genotype", magnitude=4.0),
                         "SNPedia rates this genotype Bad (magnitude 4).")
        self.assertEqual(w("risks", kind="genoset", magnitude=2.5),
                         "SNPedia rates this genotype combination Bad (magnitude 2.5).")

    def test_why_prs_boundaries(self):
        w = lambda p: discovery._why("polygenic_extremes", percentile=p,
                                 reference_population="EUR")
        art = " A value beyond every reference individual can also indicate a scoring artifact."
        self.assertEqual(w(100.0), "In the top <0.1% of EUR reference individuals for this "
                                   "score (percentile 100)." + art)
        self.assertEqual(w(0.0), "In the bottom <0.1% of EUR reference individuals for "
                                 "this score (percentile 0)." + art)
        # 99.9 is inside 0<p<100: x = 100-99.9 must be exactly 0.1 (float subtraction
        # gives 0.0999999...), no '<', no artifact sentence, never 'top 0%'.
        self.assertEqual(w(99.9), "In the top 0.1% of EUR reference individuals for this "
                                  "score (percentile 99.9).")
        self.assertEqual(w(0.1), "In the bottom 0.1% of EUR reference individuals for "
                                 "this score (percentile 0.1).")
        self.assertEqual(w(50.0), "In the top 50% of EUR reference individuals for this "
                                  "score (percentile 50).")
        self.assertEqual(w(97.0), "In the top 3% of EUR reference individuals for this "
                                  "score (percentile 97).")

    def test_direction_mapping(self):
        d = trait_rules.direction
        self.assertEqual((d("Good"), d("good "), d("Bad"), d(" BAD")),
                         ("good", "good", "bad", "bad"))
        # surprising has no repute filter, so arbitrary stored values reach the mapping
        self.assertEqual((d("Neutral"), d(None), d(""), d("mixed")), ("unknown",) * 4)

    def test_low_confidence(self):
        lc = call_quality.low_confidence
        self.assertTrue(lc(4, 99, "PASS"))           # depth below 10
        self.assertTrue(lc(40, 5, "PASS"))           # quality below 20
        self.assertTrue(lc(40, 99, "LowQual"))       # filter not PASS
        self.assertFalse(lc(40, 99, "PASS"))
        # unknown is NOT high quality, but it is not flagged low either
        self.assertFalse(lc(None, None, None))
        self.assertFalse(lc(10, 20, "PASS"))         # thresholds are strict <

    def test_snpedia_basis_strings(self):
        b = finding_evidence._snpedia_basis
        self.assertEqual(b(6, 5, 0, 4), "cites 6 papers; 5 in local corpus, best is a "
                                        "meta-analysis, systematic review or guideline (tier 4)")
        self.assertEqual(b(3, 0, 0, None), "cites 3 papers; none in local corpus")
        self.assertEqual(b(0, 0, 0, None), "cites no papers")
        self.assertEqual(b(1, 0, 0, None), "cites 1 paper; none in local corpus")
        self.assertEqual(b(2, 2, 2, None), "cites 2 papers; 2 in local corpus "
                                           "(2 retracted, excluded), none usable")
        self.assertEqual(b(4, 3, 1, 2), "cites 4 papers; 3 in local corpus (1 retracted, "
                                        "excluded), best is a review or case report (tier 2)")
        self.assertEqual(b(1, 1, 0, 1), "cites 1 paper; 1 in local corpus, best is an "
                                        "untyped paper (tier 1)")
        self.assertEqual(b(1, 1, 0, 3), "cites 1 paper; 1 in local corpus, best is a "
                                        "controlled or comparative study (tier 3)")

    def test_grade_from_tiers(self):
        g = finding_evidence._grade_from_tiers
        self.assertEqual([g([4, 1]), g([3]), g([2, 1]), g([1]), g([])],
                         ["A", "B", "C", "C", "D"])

    def test_evidence_for_null_tier_and_pmid_order(self):
        """NULL tier counts as 1 (C), NULL retracted as not retracted (the loader
        coerces); pmids list excludes retracted + absent, tier desc then NUMERIC pmid."""
        tiers = {"999": (4, False), "1001": (4, False), "1002": (3, False),
                 "1010": (1, False), "1007": (4, True)}
        ev = finding_evidence.grade_citations(["1010", "1002", "1001", "999", "1007", "1099"], tiers)
        self.assertEqual(ev.pmids, ["999", "1001", "1002", "1010"])  # 999 < 1001 numerically
        self.assertEqual(ev.grade, "A")
        self.assertEqual(ev.basis, "cites 6 papers; 5 in local corpus (1 retracted, "
                                   "excluded), best is a meta-analysis, systematic review "
                                   "or guideline (tier 4)")
        only_null = finding_evidence.grade_citations(["1010"], tiers)
        self.assertEqual(only_null.grade, "C")

    def test_grade_prs_table(self):
        g = trait_rules.grade_prs
        self.assertEqual(g([], None), "B")
        self.assertEqual(g(["palindromic"], None), "B")        # decision: stays visible, B
        self.assertEqual(g(["low_coverage"], None), "C")
        self.assertEqual(g(["low_coverage", "palindromic"], None), "C")
        self.assertEqual(g([], "reference_population_mismatch"), "C")
        self.assertEqual(g(["palindromic"], "reference_population_mismatch"), "C")
        self.assertEqual(g(["low_coverage"], "reference_population_mismatch"), "C")
        self.assertEqual(g(["foo"], None), "D")                # fails closed
        self.assertEqual(g(["palindromic", "foo"], "reference_population_mismatch"), "D")

    def test_prs_basis_strings(self):
        b = discovery._prs_basis
        self.assertEqual(b(0.97, [], None), "published PGS Catalog score; coverage 0.97; "
                                            "no validation metric stored")
        self.assertEqual(b(0.97, ["palindromic"], None),
                         "published PGS Catalog score; coverage 0.97; "
                         "no validation metric stored")      # palindromic adds no clause
        self.assertEqual(b(0.91, ["low_coverage"], None),
                         "published PGS Catalog score; coverage 0.91; no validation metric "
                         "stored; low coverage (below 0.95)")
        self.assertEqual(b(0.98, [], "reference_population_mismatch"),
                         "published PGS Catalog score; coverage 0.98; no validation metric "
                         "stored; reference population mismatch (genome population differs "
                         "from the reference panel used)")
        self.assertEqual(b(0.98, ["foo"], None),
                         "published PGS Catalog score; coverage 0.98; no validation metric "
                         "stored; unrecognised caveat 'foo' (graded D, fail closed)")

    def test_trait_key(self):
        k = trait_rules.trait_key
        self.assertEqual(k("B,A", None, "S1"), k("A, B", None, "S2"))
        self.assertNotEqual(k("A,B", None, "S1"), k("A,C", None, "S2"))
        self.assertEqual(k(None, "  Height ", "S1"), k("", "height", "S2"))
        self.assertNotEqual(k(None, None, "S1"), k(None, None, "S2"))  # each its own trait

    def test_lens_key_low_confidence_sorts_last_then_lens_keys(self):
        ev = lambda g: Evidence(grade=g, basis="b")
        mk = lambda id_, mag, g, low, freq=0.02: discovery_ranking.GenotypeCandidate(
            kind="genotype", id=id_, title="t", evidence=ev(g), magnitude=mag, repute="Good",
            rarity=Rarity(population="EUR", genotype_freq=freq, phrase="p"),
            call=CallQuality(low_confidence=low))
        a, b, c = mk("a", 2.0, "B", False), mk("b", 5.0, "A", False), mk("c", 9.0, "A", True, 0.001)
        self.assertEqual([x.id for x in sorted([c, a, b], key=lambda x: discovery_ranking.genotype_key("good_news", x))],
                         ["b", "a", "c"])             # grade, then magnitude; low-conf last
        self.assertEqual([x.id for x in sorted([c, a, b], key=lambda x: discovery_ranking.genotype_key("risks", x))],
                         ["b", "a", "c"])             # magnitude desc, low-conf last
        d = mk("d", 1.0, "D", False, 0.01)
        self.assertEqual([x.id for x in sorted([a, b, c, d], key=lambda x: discovery_ranking.genotype_key("surprising", x))],
                         ["d", "b", "a", "c"])        # freq asc: d(0.01) first, c last


    def test_lens_keys_distinguish_magnitude_grade_and_id_ties(self):
        def candidate(id_, grade, magnitude):
            return discovery_ranking.GenotypeCandidate(
                kind="genotype", id=id_, title=id_, evidence=Evidence(grade=grade, basis=""),
                magnitude=magnitude, repute="Good")

        candidates = [candidate("b", "B", 2), candidate("a", "B", 2),
                      candidate("c", "C", 3), candidate("d", None, 2)]
        for lens, ids in (("good_news", ["a", "b", "c", "d"]),
                          ("risks", ["c", "a", "b", "d"])):
            with self.subTest(lens=lens):
                ordered = sorted(candidates, key=lambda c: discovery_ranking.genotype_key(lens, c))
                self.assertEqual([c.id for c in ordered], ids)


# ─── genotype / genoset lenses over the fixture world ────────────────────────
class DiscoverGenotypeTests(_WorldCase):
    def test_rarity_must_account_for_every_carried_pair(self):
        # Dropping even one row shifts subsequent rarity values to different calls.
        with (mock.patch.object(discovery, "_discover_rarity", return_value=[]),
              self.assertLogs("genoscope.tools", level="ERROR") as logged):
            out = run(discover(lens="surprising", population="EUR"))
        self.assertIsInstance(out, ErrorOut)
        self.assertIn("ValueError", out.message)
        self.assertIn("zip", logged.output[0])

    def test_surprising_ranks_by_rarity_not_magnitude(self):
        """A rare, well-supported genotype beats a common high-magnitude one; the common
        one (rs102, mag 4, freq 0.40) is not 'surprising' at all.

        `lens='surprising'` is now explicit: this is about that lens's rarity ordering,
        not about whatever the default deck happens to mix (the default is `highlights`).
        `min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        out = run(discover(lens="surprising", min_evidence="B"))
        self.assertIsInstance(out, DiscoverOut)
        self.assertEqual((out.population, out.population_source), ("EUR", "inferred"))
        self.assertTrue(any("inferred as EUR" in n and "confidence" in n for n in out.notes))
        # freq asc (0.02, 0.03); rs107 (0.03, grade A mag 1.5) vs ACTN3 (0.03, A, mag 2.1):
        # equal freq+grade -> magnitude desc. rs106 (0.01) is low-confidence -> last.
        self.assertEqual(self.ids(out), ["rs101", "rs1815739", "rs107", "rs106"])
        self.assertNotIn("rs102", self.ids(out))
        top = out.insights[0]
        self.assertEqual(top.rarity.genotype_freq, 0.02)
        self.assertEqual(top.rarity.phrase, "about 1 in 50 people of EUR ancestry")
        self.assertEqual(top.why, "Rare in EUR ancestry (about 1 in 50 people of EUR "
                                  "ancestry); SNPedia magnitude 2.")
        self.assertEqual(top.title, "GENA (A;G): rare good thing")
        self.assertEqual(top.direction, "good")

    def test_rs103_weak_evidence_withheld_at_grade_b_and_explained(self):
        """rs103 is rare (0.04) but cites only a review (grade C): withheld at
        min_evidence=B, counted, and the short page says why (never silently empty).

        Lens pinned: the withheld count and note are this lens's own (the `highlights`
        deck computes its own count over five sources).
        `min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        out = run(discover(lens="surprising", min_evidence="B"))
        self.assertNotIn("rs103", self.ids(out))
        self.assertEqual(out.withheld_below_evidence, 1)
        self.assertIn("1 more candidates graded below B were withheld; "
                      "pass min_evidence='C' to include them", out.notes)
        out_c = run(discover(lens="surprising", min_evidence="C", limit=25))
        self.assertIn("rs103", self.ids(out_c))
        self.assertEqual(out_c.withheld_below_evidence, 0)
        self.assertFalse(any("were withheld" in n for n in out_c.notes))
        self.assertEqual(self.by_id(out_c, "rs103").evidence.grade, "C")

    def test_the_default_bar_withholds_nothing_and_says_nothing(self):
        """Owner decision 2026-12-13: `min_evidence` defaults to 'D', the floor, so every
        grade reaches the caller. rs103 (grade C) is the fixture's weakest candidate: on
        the default call it is present, the withheld count is 0, and no note claims
        anything was held back. This is the test that would fail if the default crept
        back up."""
        out = run(discover(lens="surprising", limit=25))
        self.assertIn("rs103", self.ids(out))
        self.assertEqual(out.withheld_below_evidence, 0)
        self.assertFalse(any("were withheld" in n for n in out.notes))
        self.assertEqual(self.ids(out), self.ids(run(discover(lens="surprising",
                                                             min_evidence="D", limit=25))))

    def test_the_default_good_news_page_keeps_every_grade(self):
        """The weak candidates that `..._at_grade_b` asserts are withheld all come back on
        the default call, and nothing is reported as held back. rs203 is the exception that
        proves the rule: it is admitted (it joins rs201's LD clump, taking it from 2 members
        to 3) but is not a page entry of its own, because clumping is not an evidence
        filter."""
        out = run(discover(lens="good_news", limit=25))
        ids = self.ids(out)
        for weak in ("rs108", "rs109", "rs110", "rs111", "gs2"):
            self.assertIn(weak, ids)
        self.assertNotIn("rs203", ids)
        self.assertEqual(self.by_id(out, "rs201").clump_size, 3)
        self.assertEqual(out.withheld_below_evidence, 0)
        self.assertFalse(any("were withheld" in n for n in out.notes))

    def test_full_page_does_not_add_withheld_note(self):
        """Lens pinned: a single lens suppresses its own withheld note on a full page.
        `min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        out = run(discover(lens="surprising", min_evidence="B", limit=1))
        self.assertEqual(len(out.insights), 1)
        self.assertEqual(out.withheld_below_evidence, 1)
        self.assertFalse(any("were withheld" in n for n in out.notes))

    def test_short_page_note_also_at_offset(self):
        """Lens pinned: this lens's own paging and shortfall note.
        `min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        first = run(discover(lens="surprising", min_evidence="B", limit=3))
        out = run(discover(**next_args(first)))  # 1 of 4 left
        self.assertEqual(self.ids(out), ["rs106"])
        self.assertTrue(any("were withheld" in n for n in out.notes))

    def test_zero_freq_label_is_not_rare_and_gets_caveat(self):
        """rs104's genotype label is stored with freq 0.0 (HapMap sparsity looks the same
        as true absence): rarity null + caveat, no ZeroDivisionError, not 'surprising'.

        Lens pinned: the point is that rs104 fails the `surprising` rarity gate."""
        sur = run(discover(lens="surprising", min_evidence="D", limit=25))
        self.assertNotIn("rs104", self.ids(sur))
        good = run(discover(lens="good_news", limit=25))
        i = self.by_id(good, "rs104")
        self.assertIsNone(i.rarity)
        self.assertIn("genotype_not_in_population_table", i.caveats)

    def test_rsid_with_no_pop_freq_rows_has_no_rarity_and_no_caveat(self):
        good = run(discover(lens="good_news", limit=25))
        i = self.by_id(good, "rs105")
        self.assertIsNone(i.rarity)
        self.assertNotIn("genotype_not_in_population_table", i.caveats)
        self.assertEqual(i.title, "rs105 (G;G): not in the population table")  # gene null

    def test_position_matched_row_with_different_genome_rsid_gets_rarity(self):
        """ACTN3: SNPedia rs1815739, genome rs1857733425. Rarity is read from the matched
        genome row, not via an rsID lookup (_user_plus_genotypes would miss it).

        Lens pinned: rarity is what makes an item `surprising`."""
        out = run(discover(lens="surprising"))
        i = self.by_id(out, "rs1815739")
        self.assertEqual(i.rarity.genotype_freq, 0.03)
        self.assertEqual(i.title, "ACTN3 (C;T): ACTN3 R577X heterozygote")
        self.assertEqual((i.call.dp, i.call.gq), (40, 99))

    def test_call_confidence(self):
        """rs106 (rarest, freq 0.01) has dp=4: flagged and sorted AFTER confident ones;
        rs107 has unknown dp/gq: not flagged, nulls stay visible.

        Lens pinned: the ordering assertion ("low-confidence last") is this lens's."""
        out = run(discover(lens="surprising"))
        self.assertEqual(self.ids(out)[-1], "rs106")
        lo = self.by_id(out, "rs106")
        self.assertTrue(lo.call.low_confidence)
        self.assertIn("low_confidence_call", lo.caveats)
        unk = self.by_id(out, "rs107")
        self.assertFalse(unk.call.low_confidence)
        self.assertEqual((unk.call.dp, unk.call.gq, unk.call.filter), (None, None, "PASS"))
        self.assertNotIn("low_confidence_call", unk.caveats)

    def test_evidence_grades_and_basis_exact(self):
        # Every SNPedia basis carries the `paper-type proxy: ` prefix (claim-evidence
        # spec §3): the grade is a proxy from cited paper types, and a reader must be able
        # to tell it from a claim-level grade without reading the rest of the sentence.
        out = run(discover(lens="good_news", min_evidence="D", limit=25))
        e = lambda i: self.by_id(out, i).evidence
        px = "paper-type proxy: "
        self.assertEqual((e("rs101").grade, e("rs101").basis),
                         ("A", px + "cites 6 papers; 5 in local corpus, best is a "
                               "meta-analysis, systematic review or guideline (tier 4)"))
        self.assertEqual(e("rs101").pmids, ["999", "1001", "1003", "1004", "1002"])
        self.assertEqual((e("rs104").grade, e("rs104").basis),
                         ("B", px + "cites 1 paper; 1 in local corpus, best is a controlled "
                               "or comparative study (tier 3)"))
        # rs203 (C) is absorbed into rs201's clump in the output; grade it directly.
        # _discover_evidence is below the prefix, which is added at insight construction.
        ev_rs, _ev_gs, _notes = discovery._discover_evidence(["rs203"], [])
        self.assertEqual(ev_rs["rs203"].grade, "C")
        self.assertEqual((e("rs108").grade, e("rs108").basis),
                         ("C", px + "cites 1 paper; 1 in local corpus, best is an untyped "
                               "paper (tier 1)"))        # NULL tier -> 1, no TypeError
        self.assertEqual(e("rs108").pmids, ["1010"])
        self.assertEqual((e("rs109").grade, e("rs109").basis, e("rs109").pmids),
                         ("D", px + "cites 2 papers; 2 in local corpus (2 retracted, "
                               "excluded), none usable", []))
        self.assertEqual((e("rs110").grade, e("rs110").basis),
                         ("D", px + "cites 1 paper; none in local corpus"))
        self.assertEqual((e("rs111").grade, e("rs111").basis),
                         ("D", px + "cites no papers"))

    def test_good_news_includes_genosets_and_only_good(self):
        out = run(discover(lens="good_news", min_evidence="D", limit=25))
        ids = self.ids(out)
        self.assertIn("gs1", ids)
        self.assertIn("gs2", ids)
        self.assertNotIn("gs3", ids)                  # Bad genoset
        self.assertNotIn("rs102", ids)                # Bad genotype
        self.assertNotIn("rs103", ids)
        self.assertTrue(all(i.direction == "good" for i in out.insights))
        gs1 = self.by_id(out, "gs1")
        self.assertEqual(gs1.title, "gs one good")
        self.assertEqual(gs1.why, "SNPedia rates this genotype combination Good "
                                  "(magnitude 3).")
        self.assertIsNone(gs1.call)
        self.assertIsNone(gs1.rarity)
        self.assertEqual(gs1.kind, "genoset")
        self.assertEqual(gs1.evidence.grade, "B")
        self.assertEqual(self.by_id(out, "gs2").title, "gs2")   # null summary -> id

    def test_risks_only_bad_and_ordering(self):
        out = run(discover(lens="risks", min_evidence="D", limit=25))
        self.assertEqual(self.ids(out), ["rs102", "rs103", "gs3"])  # mag 4, 3, 2.5
        self.assertTrue(all(i.direction == "bad" for i in out.insights))
        self.assertEqual(out.insights[0].why, "SNPedia rates this genotype Bad (magnitude 4).")
        self.assertEqual(out.insights[2].why,
                         "SNPedia rates this genotype combination Bad (magnitude 2.5).")

    def test_good_news_withholds_weak_evidence_at_grade_b(self):
        """`min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        out = run(discover(lens="good_news", min_evidence="B", limit=25))
        ids = self.ids(out)
        for weak in ("rs203", "rs108", "rs109", "rs110", "rs111", "gs2"):
            self.assertNotIn(weak, ids)
        self.assertEqual(out.withheld_below_evidence, 6)
        self.assertEqual(out.total_matches, len(ids))
        # grade A first (magnitude desc inside), then B; low-confidence calls sort last
        grades = [i.evidence.grade for i in out.insights if not i.call or
                  not i.call.low_confidence]
        self.assertEqual(grades, sorted(grades))
        self.assertTrue(out.insights[-1].call.low_confidence)

    def test_clump_lead_is_the_lenses_best_not_highest_magnitude(self):
        """rs201 (A, mag 1.5), rs202 (B, 3.0), rs203 (C, 5.0) share one LD block. Under
        good_news (grade first) the lead is rs201 though rs203 has the top magnitude."""
        out = run(discover(lens="good_news", min_evidence="C", limit=25))
        ids = self.ids(out)
        self.assertIn("rs201", ids)
        self.assertNotIn("rs202", ids)
        self.assertNotIn("rs203", ids)
        lead = self.by_id(out, "rs201")
        self.assertEqual(lead.clump_size, 3)
        self.assertIn("correlated_with_2_other_findings", lead.caveats)

    def test_clump_counts_after_withholding(self):
        """Withheld members never join a clump: at min_evidence B only rs201+rs202 remain.
        `min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        out = run(discover(lens="good_news", min_evidence="B", limit=25))
        self.assertEqual(self.by_id(out, "rs201").clump_size, 2)

    def test_paging_has_no_overlap_or_gap_and_interleaves_genosets(self):
        full = run(discover(lens="good_news", min_evidence="D", limit=25))
        pages = []
        args = dict(lens="good_news", min_evidence="D", limit=2)
        while args:
            page = run(discover(**args))
            pages += self.ids(page)
            args = next_args(page) if page.more_results else {}
        self.assertEqual(pages, self.ids(full))
        self.assertEqual(len(set(pages)), len(pages))
        # total = clump leads + genosets (genosets are not clumped)
        self.assertEqual(full.total_matches, len(full.insights))
        kinds = [i.kind for i in full.insights]
        self.assertIn("genoset", kinds[:-1])   # a genoset sits between genotype leads

    def test_no_candidates_note_and_out_of_range_page(self):
        """risks with an unreachable magnitude is not constructible here, so use a
        lens/evidence combination with candidates, then page past them."""
        full = run(discover(lens="risks", min_evidence="D", limit=25))
        beyond = run(discovery.discover(lens="risks", min_evidence="D", offset=50))
        self.assertEqual(beyond.insights, [])
        self.assertEqual(beyond.total_matches, full.total_matches)
        self.assertFalse(any("no candidates for lens" in n for n in beyond.notes))

    def test_out_of_range_page_still_reports_withheld(self):
        """Lens pinned: a single lens's own withheld note survives an empty page.
        `min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        out = run(discovery.discover(lens="surprising", min_evidence="B", offset=50))
        self.assertEqual(out.insights, [])
        self.assertGreater(out.withheld_below_evidence, 0)
        self.assertTrue(any("were withheld" in n for n in out.notes))
        self.assertFalse(any("no candidates for lens" in n for n in out.notes))

    def test_offset_minus_three_behaves_as_zero(self):
        """The tool clamps with max(0, int(offset)); a raw -3 would slice ordered[-3:]."""
        a = run(discover(lens="good_news", offset=-3))
        b = run(discover(lens="good_news", offset=0))
        self.assertIsInstance(a, DiscoverOut)
        self.assertEqual(self.ids(a), self.ids(b))

    def test_validation_errors_list_valid_values(self):
        e = run(discover(lens="nope"))
        self.assertIsInstance(e, ErrorOut)
        # all seven, so a caller is never told to pick from a stale list
        for lens in ("surprising", "good_news", "risks", "polygenic_extremes", "fun",
                     "highlights", "actionable"):
            self.assertIn(lens, e.message)
        e = run(discover(min_evidence="Z"))
        self.assertIsInstance(e, ErrorOut)
        self.assertIn("'A', 'B', 'C', 'D'", e.message)
        e = run(discover(population="XYZ"))
        self.assertIsInstance(e, ErrorOut)
        for p in ("AFR", "AMR", "EAS", "EUR", "SAS"):
            self.assertIn(p, e.message)

    def test_case_insensitive_args_are_normalised(self):
        out = run(discover(lens="Surprising", min_evidence="b", population="eur"))
        self.assertEqual((out.min_evidence, out.population, out.population_source),
                         ("B", "EUR", "caller"))
        self.assertEqual(out.lens, "surprising")
        self.assertEqual(run(discover(lens=" Good_News ")).lens, "good_news")

    def test_limit_clamped_to_one(self):
        self.assertEqual(len(run(discover(lens="surprising", limit=0)).insights), 1)

    def test_envelope_has_no_content_and_next_style(self):
        self.assertNotIn("content", Insight.model_fields)
        out = run(discover(lens="good_news", min_evidence="D", limit=25))
        for i in out.insights:
            self.assertFalse(any("content" in n for n in i.next))
        i = self.by_id(out, "rs101")
        # by_id_hint is the first drill-down, in the Finding.by_id_hint style
        self.assertEqual(i.by_id_hint(), "query_findings(rsid='rs101', population='EUR')")
        self.assertEqual(i.next, ["query_findings(rsid='rs101', population='EUR')",
                                  "search_literature(pmid='999')"])

    def test_next_omits_literature_when_no_usable_paper_in_corpus(self):
        out = run(discover(lens="good_news", min_evidence="D", limit=25))
        for rs in ("rs109", "rs110", "rs111"):     # retracted-only / absent / none
            self.assertEqual(self.by_id(out, rs).next,
                             [f"query_findings(rsid='{rs}', population='EUR')"])
        gs2 = self.by_id(out, "gs2")               # genoset citing nothing
        self.assertEqual(gs2.next, [])
        self.assertEqual(self.by_id(out, "gs1").next, ["search_literature(pmid='1005')"])

    def test_every_emitted_next_resolves(self):
        """Parse each `next` string and run the real tool: none may return an error
        (search_literature(pmid=...) raises NotFound for a PMID outside the mirror)."""
        n = 0
        for lens in ("surprising", "good_news", "risks"):
            out = run(discover(lens=lens, min_evidence="D", limit=25))
            for i in out.insights:
                for s in i.next:
                    res = _exec_next(s)
                    self.assertNotIsInstance(res, ErrorOut, f"{s}: {res}")
                    n += 1
        self.assertGreater(n, 10)

    def test_drilldown_rarity_matches_insight(self):
        """query_findings(population=...) reproduces the insight's rarity frequency.

        Lens pinned: the rarity that is being reproduced is the `surprising` one."""
        out = run(discover(lens="surprising"))
        i = self.by_id(out, "rs101")
        res = _exec_next(i.next[0])
        f = res.findings[0]
        self.assertEqual((f.population, f.population_geno_freq),
                         ("EUR", i.rarity.genotype_freq))

    def test_caller_population_other_than_eur_has_no_rows(self):
        """Rarity is per population: with AFR requested nothing in the fixture has an AFR
        row, so surprising is empty and says why (not an invented frequency)."""
        out = run(discover(lens="surprising", population="AFR"))
        self.assertEqual((out.population, out.population_source), ("AFR", "caller"))
        self.assertEqual(out.insights, [])
        self.assertTrue(any("no candidates for lens 'surprising'" in n for n in out.notes))
        self.assertTrue(all("population=" not in s or "'AFR'" in s
                            for i in out.insights for s in i.next))

    def test_highlights_still_fills_from_other_sources_for_that_population(self):
        """The rewritten half of the test above (claim-evidence spec §12): a population
        with no rarity rows empties `surprising`, but the DEFAULT deck must not go empty
        with it — it still fills from the panel and good_news, and says nothing about
        "no candidates"."""
        out = run(discover(population="AFR", limit=25))
        self.assertEqual(out.lens, "highlights")
        self.assertTrue(out.insights)
        self.assertEqual({i.source for i in out.insights} & {"curated_panel", "snpedia"},
                         {"curated_panel", "snpedia"})
        self.assertFalse(any("no candidates" in n for n in out.notes))


def _exec_next(s):
    """Execute a `next` string against the registered tools without eval()."""
    call = ast.parse(s, mode="eval").body
    kwargs = {k.arg: ast.literal_eval(k.value) for k in call.keywords}
    fn = {"query_findings": query_findings, "polygenic_scores": polygenic_scores,
          "search_literature": search_literature}[call.func.id]
    return run(fn(**kwargs))


class DiscoverEnvelopeTests(_WorldCase):
    def test_tool_description_has_use_when_line_and_examples(self):
        tool = next(t for t in run(mcp.list_tools()) if t.name == "discover")
        d = tool.description
        d = " ".join(d.split())   # the docstring is wrapped; compare the prose
        self.assertIn("Use when the user asks what is interesting, surprising, good or "
                      "notable about their genome and you don't know what to look up.", d)
        for ex in ("discover()", "discover(lens='good_news')",
                   "discover(lens='polygenic_extremes', min_evidence='C')"):
            self.assertIn(ex, d)
        self.assertLess(len(d), 2000)
        # "not medical advice" was dropped from this description (steering-v2 D2): the
        # disclaimer belongs where it is sent every session (app.INSTRUCTIONS, line 1,
        # pinned by test_steering_text) and `discover`'s own response never carried it,
        # only the docstring did. Per-tool text points at the limits instead.
        for rule in ("PROXY", "base_rate", "low_confidence_call", "clump_size",
                     "server instructions", "do not re-rank"):
            self.assertIn(rule, d)
        self.assertIsNotNone(tool.outputSchema)

    def test_capped_shedding_sets_truncated(self):
        full = run(discover(lens="good_news", min_evidence="D", limit=25))
        with budget(len(full.model_dump_json()) // 2):
            out = run(discover(lens="good_news", min_evidence="D", limit=25))
        self.assertIsInstance(out, DiscoverOut)
        self.assertTrue(out.truncated)
        self.assertLess(len(out.insights), len(full.insights))
        self.assertEqual(out.total_matches, full.total_matches)
        self.assertIn("continue from offset=", out.truncation)

    def test_genoscope_error_becomes_error_out(self):
        self.assertIsInstance(run(discover(lens="nope")), ErrorOut)

    def test_usage_event_written(self):
        usage._reset_for_tests()
        self.addCleanup(usage._reset_for_tests)
        log = os.path.join(self.tmp, "usage.jsonl")
        with mock.patch.dict(os.environ, GENOSCOPE_USAGE_LOG=log, GENOSCOPE_USAGE_LOG_ARGS=""):
            out = run(discover(lens="good_news", limit=3))
        with open(log) as fh:
            rows = [json.loads(line) for line in fh]
        (row,) = rows
        self.assertEqual((row["tool"], row["outcome"]), ("discover", "ok"))
        self.assertEqual(row["result"], {"total_matches": out.total_matches,
                                         "returned": 3, "truncated": False})
        self.assertNotIn("args", row)
        self.assertNotIn("good_news", json.dumps(row))


class DiscoverLimitClampTests(_WorldCase):
    """limit=1000 clamps to _DISCOVER_LIMIT_MAX; needs more than 25 eligible insights."""
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        # 30 extra Good genotypes + loci via the rsID fallback, no pop_freq needed
        c = sqlite3.connect(cls.paths["snpedia"])
        g = sqlite3.connect(cls.paths["genome"])
        for i in range(30):
            rs = f"rs882{i:02d}"
            c.execute("INSERT INTO genotype_attrs VALUES (?,?,?,?,?,?,?)",
                      (rs, "A", "G", 1.5, "Good", f"bulk {i}", "plus"))
            c.execute("INSERT INTO gene_lookup VALUES (?,?)", (rs, f"BULK{i:02d}"))
            g.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                      "VALUES ('7',?,?,'A','G',60,'PASS','0/1',40,99)",
                      (100000 * (i + 1), rs))
        c.commit(); c.close(); g.commit(); g.close()

    def test_limit_clamped_to_25(self):
        out = run(discover(lens="good_news", min_evidence="D", limit=1000))
        self.assertEqual(len(out.insights), 25)
        self.assertGreater(out.total_matches, 25)


# ─── degraded sources ────────────────────────────────────────────────────────
class DiscoverDegradationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def world(self, name, **kw):
        return build_world(os.path.join(self.tmp, name), **kw)

    def test_damaged_snpedia_returns_one_structured_error_and_usage_event_per_call(self):
        paths = self.world("damaged", snpedia=False)
        with open(paths["snpedia"], "wb") as fh:
            fh.write(b"damaged SNPedia fixture\n" * 10)
        usage._reset_for_tests()
        self.addCleanup(usage._reset_for_tests)
        for lens in ("surprising", "good_news", "risks", "polygenic_extremes", "fun",
                     "highlights", "actionable"):
            log = os.path.join(self.tmp, f"{lens}.jsonl")
            with self.subTest(lens=lens), use(paths), mock.patch.dict(
                    os.environ, GENOSCOPE_USAGE_LOG=log):
                _, result = run(mcp.call_tool("discover", {"lens": lens}))
                result = result.get("result", result)
                self.assertEqual((result["error"], result["error_type"], result["entity"]),
                                 (True, "error", "snpedia"))
                self.assertIn("unreadable", result["message"])
                self.assertIn("rebuild or restore", result["suggestion"])
                with open(log) as fh:
                    (row,) = [json.loads(line) for line in fh]
                self.assertEqual((row["tool"], row["outcome"], row["error_type"], row["result"]),
                                 ("discover", "error", result["error_type"], None))

    def test_pop_freq_missing_no_population_given(self):
        """No pop_freq and no caller population: rarity null everywhere, surprising returns
        0 with a note that rarity is unavailable (never an invented frequency)."""
        with use(self.world("a", pop_freq=False)):
            out = run(discover(lens="surprising"))
            self.assertEqual((out.population, out.population_source), (None, None))
            self.assertEqual(out.insights, [])
            self.assertIn("population frequency table (pop_freq) is not built; genotype "
                          "rarity is unavailable", out.notes)
            good = run(discover(lens="good_news", limit=25))
            self.assertTrue(good.insights)
            self.assertTrue(all(i.rarity is None for i in good.insights))

    def test_caller_population_with_pop_freq_missing(self):
        """Verification 15: caller population is kept, rarity null, surprising returns 0
        with the missing-table note and NOT the 'frequency below 5%' text."""
        with use(self.world("b", pop_freq=False)):
            out = run(discover(lens="surprising", population="EUR"))
            self.assertEqual((out.population, out.population_source), ("EUR", "caller"))
            self.assertEqual(out.insights, [])
            note = ("population frequency table (pop_freq) is not built; genotype rarity "
                    "is unavailable")
            self.assertIn(note, out.notes)
            self.assertFalse(any("frequency below 5%" in n for n in out.notes))
            for lens in ("good_news", "risks"):
                o = run(discover(lens=lens, population="EUR", min_evidence="D", limit=25))
                self.assertTrue(o.insights)
                self.assertIn(note, o.notes)
                self.assertTrue(all(i.rarity is None for i in o.insights))
                self.assertEqual(o.population, "EUR")

    def test_too_few_markers_means_no_population(self):
        """Only 19 usable markers -> inference returns None -> population None."""
        with use(self.world("c", n_markers=19)):
            out = run(discover(lens="surprising"))
            self.assertEqual((out.population, out.population_source), (None, None))
            self.assertEqual(out.insights, [])
            self.assertTrue(any("could not be inferred" in n for n in out.notes))
            self.assertFalse(any("frequency below 5%" in n for n in out.notes))
            self.assertTrue(all(i.rarity is None for i in
                                run(discover(lens="good_news", limit=25)).insights))

    def test_pubmed_file_absent(self):
        """No pubmed.sqlite: no exception, grade null, filter not applied, no
        search_literature drill-down, note says so."""
        with use(self.world("d", pubmed="absent")):
            out = run(discover(lens="good_news", limit=25))
            self.assertIsInstance(out, DiscoverOut)
            ev = "evidence tiers unavailable (no PubMed corpus)"
            # the degraded path carries the prefix too, so the §3 closed set holds for
            # EVERY insight of every lens (claim-evidence spec §3); the NOTE is unprefixed
            self.assertTrue(out.insights)
            for i in out.insights:
                self.assertEqual((i.evidence.grade, i.evidence.basis, i.evidence.pmids),
                                 (None, "paper-type proxy: " + ev, []))
                self.assertFalse(any(s.startswith("search_literature") for s in i.next))
            self.assertEqual(out.withheld_below_evidence, 0)
            self.assertTrue(any(ev in n and "not applied" in n for n in out.notes))
            self.assertIn("rs111", [i.id for i in out.insights])  # D-ish items kept

    def test_missing_evidence_columns_require_a_new_corpus(self):
        with use(self.world("e", pubmed="no_tier")):
            out = run(discover(lens="good_news", limit=25))
            self.assertIsInstance(out, ErrorOut)
            self.assertEqual(out.entity, "pubmed")

    def test_evidence_tier_without_retracted_column(self):
        """A missing retraction column must not let withdrawn papers support a grade."""
        with use(self.world("f", pubmed="no_retracted")):
            out = run(discover(lens="good_news", limit=25))
            self.assertIsInstance(out, ErrorOut)
            self.assertEqual(out.entity, "pubmed")

    def test_citation_tables_absent_is_null_not_grade_d(self):
        """Without snpedia_references/snpedia_pages 'cites no papers' would be false: the
        grade is null (genotypes AND genosets), min_evidence B still returns insights, and
        findings.attach_genoset_content is never called."""
        with use(self.world("with-citations")), mock.patch.object(
                findings, "attach_genoset_content", wraps=findings.attach_genoset_content) as attach:
            self.assertIsInstance(run(discover(lens="good_news", limit=25)), DiscoverOut)
            attach.assert_called_once()
        with use(self.world("g", citation_tables=False)):
            with mock.patch.object(findings, "attach_genoset_content") as m:
                out = run(discover(lens="good_news", limit=25))
            m.assert_not_called()
            self.assertIsInstance(out, DiscoverOut)
            self.assertTrue(out.insights)
            self.assertIn("gs1", [i.id for i in out.insights])
            basis = ("paper-type proxy: citation tables unavailable "
                     "(snpedia_references / snpedia_pages not built)")
            for i in out.insights:
                self.assertEqual((i.evidence.grade, i.evidence.basis, i.evidence.pmids),
                                 (None, basis, []))
            self.assertEqual(out.withheld_below_evidence, 0)
            self.assertTrue(any("snpedia_references / snpedia_pages" in n for n in out.notes))

    def test_genome_without_dp_gq(self):
        """A current upload with no DP/GQ values gives null quality fields.

        Rewritten for the new default (claim-evidence spec §12): the default deck mixes
        sources, and a polygenic or pharmacogene insight has no `call` at all. So the
        assertion is split: items WITH a call must show the nulls, and the no-call kinds
        must keep `call is None` rather than acquiring a fabricated one."""
        with use(self.world("h", dpgq=False, prs=_PRS_MINI)):
            out = run(discover(limit=25))
            self.assertTrue(out.insights)
            with_call = [i for i in out.insights if i.call is not None]
            self.assertTrue(with_call)
            for i in with_call:
                self.assertEqual((i.call.dp, i.call.gq, i.call.low_confidence),
                                 (None, None, False))
            for i in out.insights:
                if i.kind in ("polygenic_score", "pharmacogene", "genoset"):
                    self.assertIsNone(i.call, i.id)
            qf = run(query_findings(rsid="rs101"))
            self.assertEqual([f.id for f in qf.findings], ["rs101"])

    def test_no_genome_is_error_out(self):
        paths = self.world("i")
        paths["genome"] = os.path.join(self.tmp, "nope.db")
        with use(paths):
            self.assertIsInstance(run(discover(lens="good_news")), ErrorOut)


# ─── polygenic_extremes ──────────────────────────────────────────────────────
class DiscoverPrsTests(_WorldCase):
    world_kwargs = {"prs": _PRS_FULL}

    def test_call_ordering_and_fields_at_grade_b(self):
        """`min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        out = run(discover(lens="polygenic_extremes", min_evidence="B"))
        self.assertEqual((out.population, out.population_source), ("EUR", "inferred"))
        # distance from 50 desc (100/0 tie 50; 99.9; 2; then 97/3/97 tie 47 by id; 96)
        self.assertEqual(self.ids(out), ["PGS030", "PGS031", "PGS032", "PGS100", "PGS010"])
        self.assertEqual(out.total_matches, 8)
        full = run(discover(lens="polygenic_extremes", min_evidence="B", limit=25))
        self.assertEqual(self.ids(full), ["PGS030", "PGS031", "PGS032", "PGS100", "PGS010",
                                          "PGS020", "PGS080", "PGS015"])
        for i in full.insights:
            self.assertIsNone(i.direction)
            self.assertIsNone(i.magnitude)
            self.assertIsNone(i.call)
            self.assertEqual((i.kind, i.source, i.evidence.pmids), ("polygenic_score",
                                                                    "pgs_catalog", []))
            self.assertIn("base_rate_applies", i.caveats)
            self.assertEqual(i.rarity.population, "EUR")
            self.assertIsNone(i.rarity.genotype_freq)

    def test_base_rate_counts_and_statement(self):
        out = run(discover(lens="polygenic_extremes"))
        b = out.base_rate
        # 16 collapsed traits with a percentile (homref + no-dist dropped); 10 in a tail
        self.assertEqual((b.traits_evaluated, b.traits_in_tails), (16, 10))
        self.assertAlmostEqual(b.expected_in_tails, 1.6)
        self.assertEqual(b.tail_percent, 5.0)
        self.assertEqual(b.statement,
                         "10 of 16 traits are in the top/bottom 5% of the reference "
                         "distribution; about 1.6 would be expected for anyone by chance "
                         "(more if scores are correlated). Being extreme on some traits "
                         "is normal.")

    def test_base_rate_independent_of_min_evidence_and_withheld_counts_tail_only(self):
        b = run(discover(lens="polygenic_extremes", min_evidence="B")).base_rate
        d = run(discover(lens="polygenic_extremes", min_evidence="D"))
        self.assertEqual(b, d.base_rate)
        default = run(discover(lens="polygenic_extremes", min_evidence="B"))
        # PGS040 and PGS090 are low-coverage in-tail traits (C); many other scores are not
        # in a tail so they are not counted as withheld
        self.assertEqual(default.withheld_below_evidence, 2)
        self.assertEqual(d.withheld_below_evidence, 0)
        self.assertEqual(d.total_matches, default.total_matches + 2)

    def test_the_default_bar_admits_the_low_coverage_scores(self):
        """The two in-tail C scores that `min_evidence='B'` withholds are on the default
        page, with nothing reported as held back (owner decision 2026-12-13)."""
        out = run(discover(lens="polygenic_extremes", limit=25))
        self.assertEqual(out.withheld_below_evidence, 0)
        self.assertFalse(any("were withheld" in n for n in out.notes))
        for pgs in ("PGS040", "PGS090"):
            self.assertIn(pgs, self.ids(out))

    def test_withheld_note_generic_when_no_mismatch(self):
        out = run(discover(lens="polygenic_extremes", min_evidence="B", limit=25))
        gen = "2 more candidates graded below B were withheld; pass min_evidence='C' to include them"
        self.assertEqual(out.notes.count(gen), 1)
        self.assertFalse(any("reference population mismatch" in n for n in out.notes))
        # a full page does not add the note
        self.assertFalse(any("were withheld" in n for n in
                             run(discover(lens="polygenic_extremes", min_evidence="B",
                                          limit=1)).notes))

    def test_trait_collapse_chosen_independently_of_percentile(self):
        """Trait One: PGS001 (pct 50) and PGS002 (pct 99), equal grade and coverage. The
        kept score is the lowest id, NOT the most extreme sibling, so the trait is not in
        a tail. 'B,A' and 'A, B' are one trait (kept PGS010, K=1); 'A,B' vs 'A,C' differ."""
        out = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
        self.assertNotIn("PGS001", self.ids(out))
        self.assertNotIn("PGS002", self.ids(out))
        i = self.by_id(out, "PGS010")
        self.assertIn("n_other_scores_for_this_trait=1", i.caveats)
        self.assertNotIn("PGS011", self.ids(out))
        self.assertNotIn("PGS012", self.ids(out))

    def test_next_for_prs_and_trait_values(self):
        out = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
        self.assertEqual(self.by_id(out, "PGS030").next,
                         ["polygenic_scores(score_id='PGS030', population='EUR')"])
        # empty trait_reported + raw efo 'B,A' / 'A, B': the unstripped-token rule yields
        # 'B' (a trait='A' would match no row because ' A' keeps its space in the raw column)
        self.assertEqual(self.by_id(out, "PGS010").next[1],
                         "polygenic_scores(trait='B', population='EUR')")
        self.assertEqual(self.by_id(out, "PGS015").next[1],
                         "polygenic_scores(trait='Multi trait', population='EUR')")

    def test_trait_next_resolves_and_kept_score_is_in_the_result(self):
        out = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
        for pid, k in (("PGS010", 1), ("PGS015", 1)):
            i = self.by_id(out, pid)
            res = _exec_next(i.next[1])
            self.assertIsInstance(res, PrsOut)
            self.assertGreaterEqual(res.total_matches, k + 1)
            self.assertIn(pid, [f.score_id for f in res.factors])

    def test_bulk_trait_kept_score_not_on_first_page(self):
        """PGS100 (bottom tail) shares 'Bulk trait' with 29 higher-percentile scores; the
        trait drill-down is paged (25) and ordered percentile desc, so page one omits the
        kept score and paging by offset reaches it."""
        out = run(discover(lens="polygenic_extremes", limit=25))
        i = self.by_id(out, "PGS100")
        self.assertIn("n_other_scores_for_this_trait=29", i.caveats)
        s = i.next[1]
        self.assertEqual(s, "polygenic_scores(trait='Bulk trait', population='EUR')")
        first = _exec_next(s)
        self.assertGreaterEqual(first.total_matches, 30)
        self.assertNotIn("PGS100", [f.score_id for f in first.factors])
        later = run(polygenic_scores(**next_args(first)))
        self.assertIn("PGS100", [f.score_id for f in later.factors])

    def test_drilldown_percentile_equals_insight_percentile_with_two_panels(self):
        """PGS080 has EUR and a larger AFR panel. Without population= the tool would use
        the most-populated (AFR) panel and report ~48.5; the emitted drill-down carries
        population='EUR' so it reproduces the insight's 97.0."""
        out = run(discover(lens="polygenic_extremes", limit=25))
        i = self.by_id(out, "PGS080")
        self.assertEqual(i.percentile, 97.0)
        res = _exec_next(i.next[0])
        self.assertEqual(res.factors[0].percentile, i.percentile)
        bare = run(polygenic_scores(score_id="PGS080"))
        self.assertNotEqual(bare.factors[0].percentile, i.percentile)

    def test_every_prs_next_resolves(self):
        out = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
        for i in out.insights:
            for s in i.next:
                res = _exec_next(s)
                self.assertIsInstance(res, PrsOut, s)
                self.assertGreaterEqual(res.total_matches, 1, s)

    def test_palindromic_only_multi_variant_score_returned_by_default(self):
        out = run(discover(lens="polygenic_extremes", limit=25))
        i = self.by_id(out, "PGS020")
        self.assertIn("palindromic", i.caveats)
        self.assertEqual(i.evidence.grade, "B")
        # `score-level: ` (claim-evidence spec §3): a polygenic grade is about the
        # score's published validation, not about any variant claim
        self.assertEqual(i.evidence.basis, "score-level: published PGS Catalog score; "
                                           "coverage 1.00; no validation metric stored")

    def test_outside_reference_range_flag_both_ends_without_changing_rank(self):
        out = run(discover(lens="polygenic_extremes", limit=25))
        art = " A value beyond every reference individual can also indicate a scoring artifact."
        hi, lo = self.by_id(out, "PGS030"), self.by_id(out, "PGS031")
        self.assertEqual(hi.percentile, 100.0)
        self.assertEqual(lo.percentile, 0.0)
        for i in (hi, lo):
            self.assertIn("outside_reference_range", i.caveats)
            self.assertTrue(i.why.endswith(art))
            self.assertEqual(i.evidence.grade, "B")
        self.assertEqual(hi.why, "In the top <0.1% of EUR reference individuals for this "
                                 "score (percentile 100)." + art)
        self.assertEqual(lo.why, "In the bottom <0.1% of EUR reference individuals for "
                                 "this score (percentile 0)." + art)
        self.assertEqual(self.ids(out)[:2], ["PGS030", "PGS031"])   # still lead the ranking
        mid = self.by_id(out, "PGS032")
        self.assertEqual(mid.why, "In the top 0.1% of EUR reference individuals for this "
                                  "score (percentile 99.9).")
        self.assertNotIn("outside_reference_range", mid.caveats)

    def test_homref_sensitive_excluded_and_counted(self):
        out = run(discover(lens="polygenic_extremes", min_evidence="D", limit=25))
        self.assertNotIn("PGS050", self.ids(out))
        self.assertTrue(any(n.startswith("1 score(s) flagged homref_sensitive") and
                            "slightly conservative" in n for n in out.notes))

    def test_afr_on_eur_only_panel_is_all_mismatch_grade_c(self):
        """AFR has a panel only for PGS080/PGS090: every other in-tail trait falls back to
        EUR and is flagged a reference-population mismatch (grade C), so the default call
        returns nothing, base_rate is unchanged vs min_evidence D, and the notes split the
        withheld traits into mismatch (Wm) and the rest (W - Wm)."""
        out = run(discover(lens="polygenic_extremes", population="AFR", min_evidence="B"))
        d = run(discover(lens="polygenic_extremes", population="AFR", min_evidence="D"))
        self.assertEqual((out.population, out.population_source), ("AFR", "caller"))
        self.assertEqual(out.insights, [])
        self.assertEqual(out.total_matches, 0)
        self.assertEqual(out.withheld_below_evidence, 9)
        self.assertEqual(out.base_rate, d.base_rate)
        mm = ("8 of the 9 in-tail traits graded below B have a reference population "
              "mismatch (the genome's population (AFR) has no reference panel for those "
              "scores); pass min_evidence='C' to include them")
        gen = "1 more candidates graded below B were withheld; pass min_evidence='C' to include them"
        self.assertEqual(out.notes.count(mm), 1)
        self.assertEqual(out.notes.count(gen), 1)
        self.assertFalse(any("no candidates for lens" in n for n in out.notes))
        c = run(discover(lens="polygenic_extremes", population="AFR", min_evidence="C",
                         limit=25))
        i = self.by_id(c, "PGS030")
        self.assertEqual(i.evidence.grade, "C")
        self.assertIn("reference_population_mismatch", i.caveats)
        self.assertEqual(i.evidence.basis,
                         "score-level: published PGS Catalog score; coverage 1.00; no "
                         "validation metric stored; reference population mismatch (genome "
                         "population differs from the reference panel used)")

    def test_no_generic_note_with_n_equal_to_w_for_prs(self):
        """For this lens only _discover_prs emits withheld notes: with all 9 withheld the
        generic note must carry n = W - Wm = 1, never n = W = 9."""
        out = run(discover(lens="polygenic_extremes", population="AFR"))
        self.assertFalse(any(n.startswith("9 more candidates") for n in out.notes))

    def test_no_tail_traits_note(self):
        with use(build_world(os.path.join(self.tmp, "none"), prs=[
                _spec("PGS070", "Trait Seventy", "EFO_70", 50)])):
            out = run(discover(lens="polygenic_extremes"))
        self.assertEqual((out.total_matches, out.withheld_below_evidence, out.insights),
                         (0, 0, []))
        self.assertEqual(out.base_rate.traits_evaluated, 1)
        self.assertEqual(out.base_rate.traits_in_tails, 0)
        self.assertEqual(out.notes.count(
            "no candidates for lens 'polygenic_extremes': no trait in a tail"), 1)

    def test_out_of_range_page_has_no_no_candidates_note(self):
        out = run(discovery.discover(lens="polygenic_extremes", offset=50, limit=5))
        self.assertEqual(out.insights, [])
        self.assertGreater(out.total_matches, 0)
        self.assertFalse(any("no candidates for lens" in n for n in out.notes))

    def test_missing_precompute_is_error_out(self):
        with use(build_world(os.path.join(self.tmp, "nopre"), prs=_PRS_MINI,
                             precompute=False)):
            e = run(discover(lens="polygenic_extremes"))
        self.assertIsInstance(e, ErrorOut)
        self.assertIn("not precomputed", e.message)

    def test_missing_prs_db_is_error_out(self):
        with use(build_world(os.path.join(self.tmp, "noprs"))):
            self.assertIsInstance(run(discover(lens="polygenic_extremes")), ErrorOut)

    def test_inference_failure_leaves_population_none_and_rarity_present(self):
        with use(build_world(os.path.join(self.tmp, "noinf"), prs=_PRS_MINI,
                             n_markers=19)):
            out = run(discover(lens="polygenic_extremes"))
        self.assertEqual((out.population, out.population_source), (None, None))
        self.assertIn("population could not be inferred; percentiles and rarity use each "
                      "score's most-populated reference panel", out.notes)
        self.assertEqual(self.ids(out), ["PGS030", "PGS031"])
        for i in out.insights:
            self.assertEqual(i.rarity.population, "EUR")     # the score's own panel
            self.assertNotIn("population=", "".join(i.next))  # omitted when None

    def test_prs_lens_without_snpedia_db_does_not_error(self):
        """polygenic_extremes needs no SNPedia data: a missing snpedia.db degrades the
        population step instead of returning ErrorOut."""
        paths = build_world(os.path.join(self.tmp, "nosn"), prs=_PRS_MINI, snpedia=False)
        with use(paths):
            none = run(discover(lens="polygenic_extremes"))
            eur = run(discover(lens="polygenic_extremes", population="EUR"))
        self.assertIsInstance(none, DiscoverOut)
        self.assertEqual(self.ids(none), ["PGS030", "PGS031"])
        self.assertIsNone(none.population)
        self.assertTrue(any("could not be inferred" in n for n in none.notes))
        self.assertIsInstance(eur, DiscoverOut)
        self.assertEqual((eur.population, eur.population_source), ("EUR", "caller"))
        self.assertEqual(self.ids(eur), ["PGS030", "PGS031"])
        self.assertTrue(any("pop_freq" in n for n in eur.notes))


class DiscoverPrsAllMismatchTests(_WorldCase):
    """All in-tail traits are EUR-only: only the mismatch note, never the generic one."""
    world_kwargs = {"prs": _PRS_MINI}

    def test_only_mismatch_note(self):
        """`min_evidence='B'` is pinned: since 2026-12-13 the default admits every
        grade, so the withholding this test is about only happens at an explicit bar.
        """
        out = run(discover(lens="polygenic_extremes", population="AFR", min_evidence="B"))
        self.assertEqual(out.insights, [])
        self.assertEqual(out.withheld_below_evidence, 2)
        self.assertEqual(out.notes, [
            "A raw percentile of 0 or 100 lies outside the reference range and can "
            "indicate a scoring artifact.",
            "2 of the 2 in-tail traits graded below B have a reference population "
            "mismatch (the genome's population (AFR) has no reference panel for those "
            "scores); pass min_evidence='C' to include them",
            # api-upgrades 1.4: no performance file in this fixture, so grading ran
            # without the validation signal and discover says so, once.
            PERF_MISSING_NOTE])

    def test_notes_exist_once_on_both_layers(self):
        """`_discover_prs` owns the notes; `_discover` must not duplicate them."""
        inner = discovery._discover_prs("AFR", "B", 5, 0)
        outer = run(discover(lens="polygenic_extremes", population="AFR", min_evidence="B"))
        self.assertEqual(inner.notes, outer.notes)
        self.assertEqual(len(outer.notes), len(set(outer.notes)))


class DiscoverPrsOutdatedDistributionsTests(_WorldCase):
    """prs.db built by older scoring code: every percentile is withheld, so the deck has
    nothing to rank. It used to report that as "no trait in a tail" — a measured negative
    result — and `highlights` dropped its PRS items with no note at all. A silent,
    plausible-looking empty answer is worse than a loud one (Rule 11), and "rebuild
    prs.db before deploying" is exactly the precondition that gets forgotten."""
    world_kwargs = {"prs": _PRS_FULL, "prs_stamped": False, "gwas": []}

    OUTDATED = ("score(s) have no percentile: prs.db's reference distributions were built "
                "by older scoring code")

    def test_the_lens_says_the_percentiles_were_withheld_and_what_fixes_it(self):
        out = run(discover(lens="polygenic_extremes", population="EUR"))
        self.assertEqual(out.insights, [])
        self.assertEqual(out.base_rate.traits_evaluated, 0)
        note = next(n for n in out.notes if self.OUTDATED in n)
        self.assertIn("build_prs_distributions.py --fill-eaf", note)   # the fix
        self.assertIn("Raw scores and coverage are unaffected", note)  # what still works
        # the reason given for the empty page names the cause, not "no trait in a tail"
        self.assertIn("no candidates for lens 'polygenic_extremes': every score's "
                      "percentile was withheld (reference distributions outdated)",
                      out.notes)
        self.assertNotIn("no candidates for lens 'polygenic_extremes': no trait in a tail",
                         out.notes)

    def test_the_count_is_the_number_of_withheld_scores(self):
        """Not a flag: the note must say how many scores it is talking about, so a partial
        rebuild is distinguishable from a whole one."""
        out = run(discover(lens="polygenic_extremes", population="EUR"))
        withheld = [f for f in run(polygenic_scores(limit=100)).factors
                    if "reference_distribution_outdated" in f.caveats]
        self.assertTrue(withheld)
        self.assertTrue(any(n.startswith(f"{len(withheld)} score(s) have no percentile")
                            for n in out.notes), out.notes)

    def test_highlights_carries_the_same_note(self):
        """`highlights` loses its PRS items to the same cause, so it must say so. The note
        is a degradation note, not a `_shortfall` one, precisely because the deck drops
        shortfall notes (they are computed against the source's own 25-item list)."""
        out = run(discover(lens="highlights", population="EUR"))
        self.assertTrue(any(self.OUTDATED in n for n in out.notes), out.notes)
        self.assertFalse(any(i.kind == "polygenic_score" for i in out.insights))
        # and the shortfall half of the pair is still dropped by the deck, as before
        self.assertFalse(any("no candidates for lens 'polygenic_extremes'" in n
                             for n in out.notes))

    def test_raw_scores_still_served_so_the_claim_in_the_note_is_true(self):
        """The note promises raw scores and coverage are unaffected; hold it to that."""
        out = run(polygenic_scores(score_id="PGS030"))
        f = out.factors[0]
        self.assertIsNone(f.percentile)
        self.assertIn("reference_distribution_outdated", f.caveats)
        self.assertIsNotNone(f.raw_score)
        self.assertGreater(f.coverage, 0)


if __name__ == "__main__":
    unittest.main()
