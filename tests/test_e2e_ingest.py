"""End-to-end ingest test: fake genome VCF -> the real pipeline -> MCP tools.

Exercises every ingest stage with NCBI responses served on loopback.

  1. a small UN-annotated VCF (ID='.') + a tiny fake reference and dbSNP cache;
  2. annotate_vcf.sh        -> rsID-annotated VCF (real; bcftools norm + annotate
                               against the fake dbSNP — fills the rsIDs);
  3. webapp.parse_to_sqlite -> result.sqlite                (real; uses bcftools);
  4. rsid_to_pmid.main      -> pmids.tsv  (real; LOCAL rsid2pmid join, no network);
  5. pmid_metadata.main     -> pubmed.sqlite + articles_fts + mesh_fts
                               (real; ncbi_eutils.request fetches local XML);
  6. fake static snpedia.db + a full-text manifest (reference data, not per-upload);
  7. the MCP tools (query_variant / query_findings / search_literature) over the
     generated DBs — including MeSH-tag recall and the list-keyword OR.

Asserts the databases are generated correctly (the annotate stage actually filled
the rsIDs, schemas/contents, the auto-built mesh_fts with its ui column) and that the
tools return the right results.

Skips if bcftools/bgzip/samtools/tabix are absent. Runs under unittest (no pytest):
    .venv/bin/python -m unittest tests.test_e2e_ingest
"""
from __future__ import annotations

import asyncio
import json
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import threading
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pmid_metadata  # noqa: E402
import rsid_to_pmid  # noqa: E402
import build_search_index  # noqa: E402
import webapp  # noqa: E402


def run(coro):
    return asyncio.new_event_loop().run_until_complete(coro)


# ── the fake genome: an UN-annotated VCF (ID='.') run through the real
# annotate_vcf.sh against a tiny fake reference + dbSNP cache, which fills the
# rsIDs. Small coordinates (chr3:5, chr1:10) keep the reference tiny; query_findings
# joins by rsID (snpedia_loci empty), so the positions need not be the real loci.
# rs53576 het (A;G); rs1801133 hom-alt (A;A) — alleles match the fake genotype_attrs.
INPUT_VCF = """\
##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="passing">
##contig=<ID=chr3,length=12>
##contig=<ID=chr1,length=15>
##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="geno qual">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE
chr3\t5\t.\tA\tG\t60\tPASS\t.\tGT:DP:GQ\t0/1:30:99
chr1\t10\t.\tG\tA\t55\tPASS\t.\tGT:DP:GQ\t1/1:25:90
"""

# Tiny reference whose bases at the variant positions match the input REF
# (chr3:5=A, chr1:10=G) so `bcftools norm -f` doesn't flag a ref mismatch.
REFERENCE = {"chr3": "GGGG" + "A" + "T" * 7, "chr1": "C" * 9 + "G" + "C" * 5}
GRCH37_CHR1_LENGTH = 249250621

# Tiny dbSNP cache: records at the variant sites carrying the rsIDs annotate copies
# into the ID column (matched by CHROM/POS/REF/ALT).
DBSNP_VCF = """\
##fileformat=VCFv4.2
##contig=<ID=chr3,length=12>
##contig=<ID=chr1,length=15>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr3\t5\trs53576\tA\tG\t.\t.\t.
chr1\t10\trs1801133\tG\tA\t.\t.\t.
"""


def _write_fasta(fa: Path, sequences: dict[str, str], *, chr1_length: int | None = None) -> None:
    """Optionally pad chr1 with Ns using short lines and bounded memory."""
    with fa.open("wb") as out:
        for chrom, sequence in sequences.items():
            length = chr1_length if chrom == "chr1" and chr1_length else len(sequence)
            if length < len(sequence):
                raise ValueError("FASTA length would truncate the fixture")
            bases = sequence.encode("ascii")
            out.write(f">{chrom}\n".encode("ascii"))
            for start in range(0, length, 80):
                line = bases[start:start + 80]
                out.write(line.ljust(min(80, length - start), b"N") + b"\n")


def _build_reference(fa: Path, *, chr1_length: int | None = None) -> Path:
    """Write + bgzip + faidx a tiny reference FASTA; return the .fa.gz path."""
    _write_fasta(fa, REFERENCE, chr1_length=chr1_length)
    subprocess.run(["bgzip", "-f", str(fa)], check=True)
    gz = fa.with_name(fa.name + ".gz")
    subprocess.run(["samtools", "faidx", str(gz)], check=True)  # .fai + .gzi
    return gz


def _build_dbsnp(vcf: Path, records: str = DBSNP_VCF) -> Path:
    """Write + sort/bgzip + index a tiny dbSNP cache; return the .vcf.gz path."""
    vcf.write_text(records)
    gz = vcf.with_name(vcf.name + ".gz")
    subprocess.run(["bcftools", "sort", str(vcf), "-O", "z", "-o", str(gz)], check=True)
    subprocess.run(["bcftools", "index", "-t", str(gz)], check=True)
    return gz


def _mesh_xml(items):
    return "".join(
        f'<MeshHeading><DescriptorName UI="{ui}" MajorTopicYN="{"Y" if major else "N"}">'
        f"{desc}</DescriptorName></MeshHeading>" for desc, ui, major in items)


def _article_xml(pmid, title, abstract, journal, year, mesh, pmcid=True):
    pmc = (f'<ArticleId IdType="pmc">PMC{pmid}</ArticleId>') if pmcid else ""
    return f"""<PubmedArticle><MedlineCitation><PMID>{pmid}</PMID><Article>
      <Journal><Title>{journal}</Title><ISOAbbreviation>{journal}</ISOAbbreviation>
        <JournalIssue><PubDate><Year>{year}</Year></PubDate></JournalIssue></Journal>
      <ArticleTitle>{title}</ArticleTitle>
      <Abstract><AbstractText>{abstract}</AbstractText></Abstract>
      <AuthorList><Author><LastName>Smith</LastName><Initials>J</Initials></Author></AuthorList>
      <PublicationTypeList><PublicationType>Journal Article</PublicationType></PublicationTypeList>
      </Article><MeshHeadingList>{_mesh_xml(mesh)}</MeshHeadingList></MedlineCitation>
      <PubmedData><ArticleIdList><ArticleId IdType="pubmed">{pmid}</ArticleId>{pmc}</ArticleIdList></PubmedData>
      </PubmedArticle>"""


# Cited papers (by snpedia_references + the rsid2pmid index). Each MeSH descriptor
# is deliberately ABSENT from the title/abstract, so a keyword can only reach it via
# the MeSH leg — the recall feature under test.
ARTICLES = {
    "1001": _article_xml("1001", "A rapid ACE genotyping method",
                         "linkage disequilibrium of intronic markers", "Hypertens Res",
                         2003, [("Hypertension", "D006973", 1), ("Humans", "D006801", 0)]),
    "1002": _article_xml("1002", "Oxytocin receptor and parenting",
                         "a study of social bonding in adults", "J Neuro",
                         2010, [("Empathy", "D004645", 1), ("Humans", "D006801", 0)]),
    "1003": _article_xml("1003", "MTHFR and folate metabolism",
                         "serum homocysteine concentrations", "J Nutr",
                         2008, [("Hyperhomocysteinemia", "D020138", 1)]),
}


class EFetch(BaseHTTPRequestHandler):
    def do_POST(self):
        params = parse_qs(self.rfile.read(int(self.headers["Content-Length"])).decode())
        if (self.path != "/efetch.fcgi" or params.get("db") != ["pubmed"]
                or params.get("retmode") != ["xml"] or "id" not in params):
            self.send_error(400)
            return
        body = "".join(ARTICLES[p] for p in params["id"][0].split(",") if p in ARTICLES)
        self.send_response(200)
        self.send_header("Content-Type", "application/xml")
        self.end_headers()
        self.wfile.write(f"<PubmedArticleSet>{body}</PubmedArticleSet>".encode())

    def log_message(self, *args):
        pass


def _build_snpedia(path):
    """A minimal STATIC snpedia.db (reference data, not per-upload). genotype_attrs
    alleles match the fake genome; snpedia_references cite the mocked PMIDs."""
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE genotype_attrs (rsid TEXT, allele1 TEXT, allele2 TEXT,
            magnitude REAL, repute TEXT, summary TEXT, orientation TEXT);
        CREATE TABLE snpedia_pages (page_id INTEGER, title TEXT, fetched_at TEXT,
            raw_json TEXT);
        CREATE TABLE snpedia_references (page_id INTEGER, pmid TEXT);
        CREATE TABLE gene_lookup (rsid TEXT PRIMARY KEY, gene TEXT);
        CREATE TABLE snpedia_loci (rsid TEXT, chrom TEXT, pos INTEGER, ref TEXT,
            alt TEXT, PRIMARY KEY(rsid,chrom,pos,ref,alt));
        CREATE TABLE ld_blocks (chrom TEXT, start INTEGER, end INTEGER,
            block_id INTEGER, population TEXT, PRIMARY KEY(chrom,start,population));
        CREATE TABLE genoset_attrs (genoset TEXT PRIMARY KEY, magnitude REAL,
            repute TEXT, summary TEXT, criteria TEXT);
        CREATE TABLE pop_freq (rsid TEXT, population TEXT, genotype TEXT, freq REAL,
            PRIMARY KEY (rsid, population, genotype));
    """)
    # Per-superpopulation genotype freqs (plus strand) for the carried genotypes
    # (genome: rs53576 A/G, rs1801133 A/A). rs1801133 A;A is rare in EUR -> flagged.
    c.executemany("INSERT INTO pop_freq VALUES (?,?,?,?)", [
        ("rs53576", "EUR", "A;G", 0.40), ("rs53576", "AFR", "A;G", 0.20),
        ("rs1801133", "EUR", "A;A", 0.005), ("rs1801133", "AFR", "A;A", 0.30),
    ])
    c.executemany("INSERT INTO genotype_attrs VALUES (?,?,?,?,?,?,?)", [
        ("rs53576", "A", "G", 2.5, "Good", "empathy and social behavior", "plus"),
        ("rs1801133", "A", "A", 2.2, "Bad", "MTHFR reduced folate", "plus"),
    ])
    c.executemany("INSERT INTO gene_lookup VALUES (?,?)", [
        ("rs53576", "OXTR"), ("rs1801133", "MTHFR")])
    # Genosets over the carried genotypes (genome: rs53576 A/G, rs1801133 A/A).
    c.executemany("INSERT INTO genoset_attrs VALUES (?,?,?,?,?)", [
        ("gs900", 3.0, "Bad", "combined risk genoset",
         "and(rs53576(A;G), rs1801133(A;A))"),                 # fires
        ("gs901", 2.0, "Bad", "does not fire",
         "and(rs53576(C;C))"),                                 # rs53576 is A/G -> no
        ("gs902", 1.0, "Good", "carries G allele",
         "or(rs53576(G))"),                                    # allele atom -> fires
        ("gs903", 2.5, "Bad", "nested genoset",
         "and(gs900, not(gs901))"),                            # nested+not -> fires
    ])

    def page(pid, title, body):
        return (pid, title, "2025-01-01T00:00:00Z",
                json.dumps({"revisions": [{"*": body}]}))
    c.executemany("INSERT INTO snpedia_pages VALUES (?,?,?,?)", [
        page(1, "Rs53576", "rs53576 in OXTR relates to empathy."),
        page(2, "Rs1801133", "rs1801133 in MTHFR affects folate."),
        page(3, "Gs900", "Detected by rs53576(A;G) and rs1801133(A;A)."),
    ])
    c.executemany("INSERT INTO snpedia_references VALUES (?,?)", [
        (1, "1001"), (1, "1002"), (2, "1003"), (3, "1001")])
    c.commit(); c.close()
    build_search_index.build_snpedia_index(path)  # snpedia_fts


def _build_rsid2pmid(path):
    """The LOCAL rsid->PMID index rsid_to_pmid joins against (build_snpedia.py
    schema). Mirrors snpedia_references so the fetched corpus covers the citations."""
    c = sqlite3.connect(path)
    c.execute("CREATE TABLE rsid2pmid (rsid TEXT, pmid TEXT)")
    c.executemany("INSERT INTO rsid2pmid VALUES (?,?)", [
        ("rs53576", "1001"), ("rs53576", "1002"), ("rs1801133", "1003")])
    c.commit(); c.close()


def _build_manifest(path):
    """Full-text manifest: search_literature's keyword search returns only
    status='downloaded' papers. Mark 1001 downloaded so the MeSH search can surface it."""
    c = sqlite3.connect(path)
    c.execute("CREATE TABLE fulltext (pmid TEXT PRIMARY KEY, pmcid TEXT, status TEXT)")
    c.executemany("INSERT INTO fulltext VALUES (?,?,?)", [
        ("1001", "PMC1001", "downloaded"),
        ("1002", "PMC1002", "downloaded"),
        ("1003", "PMC1003", "downloaded")])
    c.commit(); c.close()


@unittest.skipUnless(all(shutil.which(t) for t in
                         ("bcftools", "bgzip", "samtools", "tabix")),
                     "bcftools/bgzip/samtools/tabix required for the ingest stage")
class E2EIngestTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="genoscope-e2e-"))
        cls.job = cls.tmp / "job"; cls.job.mkdir()

        # tiny fake reference + dbSNP cache for the real annotate stage
        ref = _build_reference(cls.tmp / "ref.fa")
        dbsnp = _build_dbsnp(cls.tmp / "dbsnp.vcf")

        # (1) un-annotated VCF -> (2) REAL annotate_vcf.sh fills rsIDs from dbSNP
        inp = cls.job / "input.vcf"; inp.write_text(INPUT_VCF)
        annotated = cls.job / "input.rsid.vcf.gz"
        ann_sh = Path(__file__).resolve().parent.parent / "annotate_vcf.sh"
        res = subprocess.run(
            ["bash", str(ann_sh), str(inp), str(annotated), str(ref), str(dbsnp)],
            capture_output=True, text=True)
        assert res.returncode == 0, (
            f"annotate_vcf.sh failed (rc={res.returncode}):\n{res.stdout}\n{res.stderr}")
        cls.annotate_log = res.stdout

        # (3) real parse_to_sqlite over the freshly annotated VCF -> result.sqlite,
        # carrying the subject demographics captured at upload (-> the MCP description)
        cls.genome = cls.job / "result.sqlite"
        cls.total, cls.with_rsid = webapp.parse_to_sqlite(
            annotated, cls.genome, annotated=True, meta={
                "source": "e2e-test", "build": "GRCh37", "subject_name": "Ada Lovelace",
                "subject_sex": "female", "subject_age": "36"})

        # static reference data (snpedia.db) + the local rsid->PMID index
        cls.snpedia = cls.tmp / "snpedia.db"; _build_snpedia(cls.snpedia)
        cls.rsidmap = cls.tmp / "rsid2pmid.sqlite"; _build_rsid2pmid(cls.rsidmap)

        # (4) real rsid_to_pmid (local join, no network) -> pmids.tsv
        cls.pmids_tsv = cls.job / "pmids.tsv"
        rc = rsid_to_pmid.main(["--from-sqlite", str(cls.genome),
                                "--snpedia-db", str(cls.rsidmap),
                                "-o", str(cls.pmids_tsv)])
        assert rc == 0, f"rsid_to_pmid rc={rc}"

        # (5) real pmid_metadata against a local NCBI fixture -> pubmed.sqlite (+fts+mesh_fts)
        cls.pubmed = cls.job / "pubmed.sqlite"
        with ThreadingHTTPServer(("127.0.0.1", 0), EFetch) as server:
            thread = threading.Thread(target=server.serve_forever, args=(0.05,), daemon=True)
            thread.start()
            try:
                endpoint = f"http://127.0.0.1:{server.server_port}"
                with mock.patch.object(pmid_metadata.ncbi, "EUTILS", endpoint):
                    rc = pmid_metadata.main([str(cls.pmids_tsv), "-o", str(cls.pubmed)])
            finally:
                server.shutdown()
                thread.join(timeout=5)
        assert rc == 0, f"pmid_metadata rc={rc}"

        # (6) full-text manifest (per-upload, normally written by pmc_fulltext.py)
        cls.manifest = cls.job / "manifest.sqlite"; _build_manifest(cls.manifest)

        # (7) point the MCP tools at the generated artifacts
        cls._env = {k: os.environ.get(k) for k in
                    ("GENOME_DB", "SNPEDIA_DB", "PUBMED_DB", "FULLTEXT_MANIFEST")}
        os.environ.update(GENOME_DB=str(cls.genome), SNPEDIA_DB=str(cls.snpedia),
                          PUBMED_DB=str(cls.pubmed), FULLTEXT_MANIFEST=str(cls.manifest))

    @classmethod
    def tearDownClass(cls):
        for k, v in cls._env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        shutil.rmtree(cls.tmp, ignore_errors=True)

    # ── database generation ──────────────────────────────────────────────
    def test_annotate_added_rsids(self):
        # The input VCF had ID='.'; annotate_vcf.sh must have filled both rsIDs from
        # the fake dbSNP cache (proves the real annotate stage ran, not pre-seeded IDs).
        self.assertIn("+2 new", self.annotate_log)

    def test_reference_mismatch_stops_before_either_annotation_path(self):
        faulty = INPUT_VCF.replace("chr3\t5\t.\tA", "chr3\t5\t.\tC")
        for rows, vcf in enumerate((faulty.split("chr1\t10")[0], faulty), 1):
            with self.subTest(rows=rows):
                source = self.tmp / "faulty.vcf"
                output = self.tmp / f"faulty-{rows}.rsid.vcf.gz"
                source.write_text(vcf)
                result = subprocess.run(
                    ["bash", str(webapp.ANNOTATE), str(source), str(output),
                     str(self.tmp / "ref.fa.gz"), str(self.tmp / "dbsnp.vcf.gz")],
                    capture_output=True, text=True, timeout=30)
                self.assertEqual(result.returncode, 3)
                self.assertIn("reference allele mismatch", result.stderr.lower())
                self.assertNotIn("chr3:5", result.stderr)
                self.assertNotIn("=== Stage 2", result.stdout)
                self.assertFalse(output.exists())

    def test_genome_db_built_correctly(self):
        self.assertEqual((self.total, self.with_rsid), (2, 2))
        with sqlite3.connect(self.genome) as c:
            c.row_factory = sqlite3.Row
            rows = {r["rsid"]: r for r in c.execute(
                "SELECT rsid,chrom,pos,ref,alt,gt,dp,gq FROM variants")}
            self.assertEqual(set(rows), {"rs53576", "rs1801133"})
            v = rows["rs53576"]
            self.assertEqual((v["chrom"], v["pos"], v["ref"], v["alt"], v["gt"],
                              v["dp"], v["gq"]), ("chr3", 5, "A", "G", "0/1", 30, 99))
            meta = dict(c.execute("SELECT key,value FROM meta"))
            self.assertEqual(meta["total_variants"], "2")
            self.assertEqual(meta["variants_with_rsid"], "2")

    def test_pmids_tsv_generated(self):
        # rsid_to_pmid writes a `rsid\tpmid\tsource` TSV (with a header) — collect the
        # numeric pmid column, the input pmid_metadata consumes.
        pmids = set()
        for ln in self.pmids_tsv.read_text().splitlines():
            parts = ln.split("\t")
            if len(parts) >= 2 and parts[1].isdigit():
                pmids.add(parts[1])
        self.assertEqual(pmids, {"1001", "1002", "1003"})

    def test_pubmed_db_and_indexes_built(self):
        with sqlite3.connect(self.pubmed) as c:
            c.row_factory = sqlite3.Row
            arts = {r["pmid"] for r in c.execute("SELECT pmid FROM articles")}
            self.assertEqual(arts, {"1001", "1002", "1003"})
            # the mesh.ui column is captured on ingest
            ui = c.execute("SELECT ui FROM mesh WHERE pmid='1001' AND descriptor='Hypertension'"
                           ).fetchone()[0]
            self.assertEqual(ui, "D006973")
            # both FTS indexes are auto-built by pmid_metadata (mesh_fts is the wiring
            # added so a fresh ingest is MeSH-searchable without a manual step)
            tabs = {r[0] for r in c.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")}
            self.assertIn("articles_fts", tabs)
            self.assertIn("mesh_fts", tabs)
            hit = {r[0] for r in c.execute(
                "SELECT pmid FROM mesh_fts WHERE mesh_fts MATCH 'hypertension'")}
            self.assertEqual(hit, {"1001"})

    # ── tools over the generated DBs ─────────────────────────────────────
    def test_query_variant(self):
        from mcp_server.tools import query_variant
        from mcp_server.schemas import VariantsOut
        r = run(query_variant(rsid="rs53576"))
        self.assertIsInstance(r, VariantsOut)
        a = r.variants[0]
        self.assertEqual((a.ref, a.alt, a.gt, a.dp), ("A", "G", "0/1", 30))

    def test_query_findings_snpedia(self):
        from mcp_server.tools import query_findings
        r = run(query_findings())
        byid = {f.id: f for f in r.findings if f.type == "snpedia"}
        self.assertEqual(set(byid), {"rs53576", "rs1801133"})
        self.assertEqual(byid["rs53576"].gene, "OXTR")
        self.assertEqual(byid["rs1801133"].gene, "MTHFR")
        self.assertTrue(byid["rs53576"].content)        # wikitext attached
        self.assertIn("1001", byid["rs53576"].pmids)    # cited PMIDs surfaced

    def test_query_findings_mesh_recall(self):
        # 'hypertension' is absent from 1001's title/abstract but is its MeSH tag;
        # 1001 is cited by carried rs53576 -> reached ONLY via the MeSH leg.
        from mcp_server.tools import query_findings
        r = run(query_findings(keyword="hypertension"))
        pmf = {f.id: f for f in r.findings if f.type == "pmid"}
        self.assertIn("1001", pmf)
        self.assertEqual(pmf["1001"].variant_id, "rs53576")

    def test_query_findings_keyword_list_or(self):
        from mcp_server.tools import query_findings
        ids = {f.id for f in run(query_findings(keyword=["hypertension", "empathy"])).findings
               if f.type == "pmid"}
        self.assertEqual(ids, {"1001", "1002"})   # MeSH OR across items

    def test_search_literature_mesh(self):
        # full-text-cached 1001 matched via MeSH (term not in its text) -> score=null.
        from mcp_server.tools import search_literature
        r = run(search_literature(query="hypertension"))
        hit = next((a for a in r.articles if a.pmid == "1001"), None)
        self.assertIsNotNone(hit)
        self.assertIsNone(hit.score)

    def test_search_literature_by_pmid(self):
        from mcp_server.tools import search_literature
        from mcp_server.schemas import LiteratureOut
        r = run(search_literature(pmid="1003"))
        self.assertIsInstance(r, LiteratureOut)
        self.assertEqual(r.articles[0].pmid, "1003")
        self.assertIn("folate", (r.articles[0].title or "").lower())

    def test_genosets_fire_in_query_findings(self):
        # Genosets (boolean rules over multiple genotypes) evaluate against the genome
        # and surface as type="genoset" findings — fired ones only.
        from mcp_server.tools import query_findings
        r = run(query_findings(limit=100))
        gs = {f.id: f for f in r.findings if f.type == "genoset"}
        self.assertEqual(set(gs), {"gs900", "gs902", "gs903"})  # gs901 must NOT fire
        self.assertEqual(gs["gs900"].magnitude, 3.0)
        self.assertEqual(gs["gs900"].repute, "Bad")
        self.assertTrue(gs["gs900"].content)            # genoset page attached
        self.assertIn("1001", gs["gs900"].pmids or [])  # cited PMID attached

    def test_genosets_excluded_under_single_variant_filter(self):
        # A by-rsID query is about one variant — genosets (multi-variant) are excluded.
        from mcp_server.tools import query_findings
        r = run(query_findings(rsid="rs53576"))
        self.assertFalse([f for f in r.findings if f.type == "genoset"])

    def test_population_frequency_annotation(self):
        # query_findings(population=...) attaches the user's genotype frequency in that
        # superpopulation + a rarity flag (ancestry-frequencies).
        from mcp_server.tools import query_findings
        eur = {f.id: f for f in run(query_findings(population="EUR")).findings
               if f.type == "snpedia"}
        self.assertEqual(eur["rs53576"].population_geno_freq, 0.40)
        self.assertIsNone(eur["rs53576"].frequency_flag)
        self.assertEqual(eur["rs1801133"].population_geno_freq, 0.005)
        self.assertEqual(eur["rs1801133"].frequency_flag, "rare_in_population")
        # a different population yields a different frequency
        afr = {f.id: f for f in run(query_findings(population="AFR")).findings
               if f.type == "snpedia"}
        self.assertEqual(afr["rs1801133"].population_geno_freq, 0.30)
        self.assertIsNone(afr["rs1801133"].frequency_flag)

    def test_infer_ancestry_uncertain_with_few_markers(self):
        # The e2e genome has only 2 pop_freq markers (< the floor) -> uncertain, but
        # the tool runs end-to-end over the built pop_freq table.
        from mcp_server.tools import infer_ancestry
        from mcp_server.schemas import AncestryOut
        a = run(infer_ancestry())
        self.assertIsInstance(a, AncestryOut)
        self.assertIsNone(a.superpopulation)
        self.assertLess(a.markers_used, 20)

    def test_demographics_available_only_on_genome_reads(self):
        # Demographics are scoped to this genome and never enter session instructions.
        import mcp_server.config as config
        from mcp_server.app import mcp
        self.assertEqual(
            config.genome_demographics(),
            {"name": "Ada Lovelace", "sex": "female", "age": "36"})
        instructions = mcp._mcp_server.create_initialization_options().instructions
        self.assertNotIn("Ada Lovelace", instructions)
        self.assertNotIn("female", instructions)
        self.assertNotIn("age 36", instructions)


if __name__ == "__main__":
    unittest.main()
