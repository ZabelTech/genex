"""Hermetic tests for the ClinVar catalog builder (`build_clinvar.py`), the bundled ACMG SF
list (`mcp_server/acmg_sf.json`) and the `clinical_variants` tool
(specs/clinical-variants/spec.md, decisions.md D1-D17).

Fixtures: a tiny synthetic genome `result.sqlite` and a tiny catalog built by calling the
builder's own `build_catalog` on a small synthetic VCF and GenCC TSV, so the builder is
exercised rather than bypassed. Genes are invented (RECA, MIXA, ...) except where the rule
under test depends on a real symbol (HFE, TTN, LMNA, MUTYH, ABCD1, GLA, APC, MLH1, BRCA2).
No network: the download path is tested with a patched `urlopen`.
"""

from __future__ import annotations

import ast
import asyncio
import contextlib
import gzip
import hashlib
import io
import itertools
import json
import os
import re
import shutil
import sqlite3
import tempfile
import unittest
from contextlib import closing, contextmanager
from unittest import mock

import build_clinvar
from tests.interface_contract import next_args
from mcp_server import clinical, config
from mcp_server.clinical import (CANNOT_SEE, CAVEAT_TEXT, INTERPRETATION_TEXT,
                                 ClinicalFinding, RULE_NOTES,
                                 SENSITIVE_GENES, acmg_rule_met, caveats_for, chrom_class,
                                 clinical_variants, held_back_call, interpret, is_common,
                                 parse_gt)
from mcp_server.errors import GenoscopeError
from mcp_server.schemas import ErrorOut
from mcp_server.server import mcp   # registers every tool
from mcp_server.summary_checks import LIVE_NOTE
from mcp_server.variant_stats import variant_stats

PINNED = "2026-01-01T00:00:00Z"
RELEASE = "2026-12-08"
REV = {0: "no_assertion_criteria_provided", 1: "criteria_provided,_single_submitter",
       2: "criteria_provided,_multiple_submitters,_no_conflicts",
       3: "reviewed_by_expert_panel", 4: "practice_guideline"}
_SENS_RE = re.compile(r"\b(" + "|".join(sorted(SENSITIVE_GENES)) + r")\b")


def run(coro):
    return asyncio.run(coro)


# ─── fixture writers ─────────────────────────────────────────────────────────
def rec(chrom, pos, vid, ref, alt, gene="RECA:1", sig="Pathogenic", stars=2,
        cond="Disease_A", disdb="MONDO:MONDO:0000001,MedGen:C0000001",
        mc="SO:0001583|missense_variant", origin="1", rs=None, af=None, revstat=None):
    """One VCF record line. `gene=None` omits GENEINFO; `sig=None` omits CLNSIG."""
    info = [f"ALLELEID={vid + 100000}"]
    if af is not None:
        info.append(f"AF_EXAC={af}")
    if cond is not None:
        info.append(f"CLNDN={cond}")
    if disdb is not None:
        info.append(f"CLNDISDB={disdb}")
    info.append(f"CLNREVSTAT={revstat or REV[stars]}")
    if sig is not None:
        info.append(f"CLNSIG={sig}")
    if gene is not None:
        info.append(f"GENEINFO={gene}")
    if mc is not None:
        info.append(f"MC={mc}")
    if origin is not None:
        info.append(f"ORIGIN={origin}")
    if rs is not None:
        info.append(f"RS={rs}")
    return "\t".join([str(chrom), str(pos), str(vid), ref, alt, ".", ".", ";".join(info)])


def make_vcf(path, records, file_date=RELEASE, reference="GRCh37",
             info_ids=build_clinvar._REQUIRED_INFO):
    head = ["##fileformat=VCFv4.1", f"##fileDate={file_date}", "##source=ClinVar"]
    if reference is not None:
        head.append(f"##reference={reference}")
    head += [f'##INFO=<ID={i},Number=.,Type=String,Description="x">' for i in info_ids]
    head.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(head + list(records)) + "\n")


def g(gene, moi="Autosomal recessive", mondo="MONDO:0000001", cls="Definitive",
      date="2026-11-30"):
    return {"gene_symbol": gene, "disease_curie": mondo, "moi_title": moi,
            "classification_title": cls, "submitted_run_date": date}


def make_gencc(path, rows, columns=("gene_symbol", "disease_curie", "disease_title",
                                    "moi_title", "classification_title",
                                    "submitted_run_date")):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(columns) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "x")) for c in columns) + "\n")


def make_genome(path, rows, meta=None):
    """rows: (chrom, pos, rsid, ref, alt, gt[, dp, gq[, filter]]); same schema and (chrom, pos)
    index as a real result.sqlite."""
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER,
            rsid TEXT, ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT,
            dp INTEGER, gq INTEGER, info TEXT);
        CREATE INDEX idx_variants_pos ON variants(chrom,pos);""")
    for r in rows:
        chrom, pos, rsid, ref, alt, gt = r[:6]
        dp, gq = (r[6], r[7]) if len(r) > 6 else (30, 50)
        filt = r[8] if len(r) > 8 else "PASS"
        c.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq,info)"
                  " VALUES (?,?,?,?,?,60,?,?,?,?,'.')",
                  (chrom, pos, rsid, ref, alt, filt, gt, dp, gq))
    c.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    c.executemany("INSERT INTO meta VALUES (?,?)", {"build": "GRCh37", **(meta or {})}.items())
    c.commit()
    c.close()


def sex_signal_rows(kind):
    """Supply autosomal and non-PAR calls away from the loci under test."""
    x_hets = {"male": 0, "female": 100, "undetermined": 50}[kind]
    y_calls = 2000 if kind == "male" else 0
    calls = (("chr1", ["0/1"] * 100 + ["1/1"] * 100),
             ("chrX", ["0/1"] * x_hets + ["1/1"] * 100),
             ("chrY", ["1/1"] * y_calls))
    return [(chrom, pos, None, "A", "G", gt) for chrom, genotypes in calls
            for pos, gt in enumerate(genotypes, start=10_000_000)]


def build_world(tmp, genome_rows, records, gencc_rows, meta=None,
                sex=None, name="w"):
    d = os.path.join(tmp, name)
    os.makedirs(d, exist_ok=True)
    vcf, tsv = os.path.join(d, "clinvar.vcf.gz"), os.path.join(d, "gencc.tsv")
    genome, cat = os.path.join(d, "result.sqlite"), os.path.join(d, "clinvar.db")
    make_vcf(vcf, records)
    make_gencc(tsv, gencc_rows)
    meta = dict(meta or {})
    if sex:
        genome_rows = [*genome_rows, *sex_signal_rows(sex)]
    meta.setdefault("total_variants", str(len(genome_rows)))
    make_genome(genome, genome_rows, meta=meta)
    if sex:
        with closing(sqlite3.connect(genome)) as c, c:
            c.row_factory = sqlite3.Row
            c.execute("INSERT INTO meta VALUES ('genome_summary_stats', ?)",
                      (json.dumps(variant_stats(c)),))
    build_clinvar.build_catalog(vcf, tsv, cat, log=lambda *a: None, built_at=PINNED)
    return {"genome": genome, "clinvar": cat, "vcf": vcf, "gencc": tsv}


@contextmanager
def use(paths):
    keys = ("GENOME_DB", "CLINVAR_DB", "GENOSCOPE_USAGE_LOG")
    prev = {k: os.environ.get(k) for k in keys}
    os.environ.update({"GENOME_DB": paths["genome"], "CLINVAR_DB": paths["clinvar"],
                       "GENOSCOPE_USAGE_LOG": "off"})
    try:
        yield
    finally:
        for k, v in prev.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


@contextmanager
def budget(n):
    key, prev = "GENOSCOPE_MAX_RESPONSE_CHARS", os.environ.get("GENOSCOPE_MAX_RESPONSE_CHARS")
    os.environ[key] = str(n)
    try:
        yield
    finally:
        if prev is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = prev


def call(paths, **kw):
    with use(paths):
        return run(clinical_variants(**kw))


def by_gene(out, sym):
    return [f for f in out.findings if any(x.symbol == sym for x in f.genes)]


def one(out, sym):
    fs = by_gene(out, sym)
    assert len(fs) == 1, (sym, [f.id for f in out.findings])
    return fs[0]


def _bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def catalog_rows(path, sql, args=()):
    with closing(sqlite3.connect(path)) as c:
        return c.execute(sql, args).fetchall()


class _Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp, True)
        clinical._ACMG_CACHE = None


# ═══ Part A: builder ═════════════════════════════════════════════════════════
_STAR_TABLE = [   # research §3, every review-status string seen in ClinVar today
    ("practice_guideline", 4),
    ("reviewed_by_expert_panel", 3),
    ("criteria_provided,_multiple_submitters,_no_conflicts", 2),
    ("criteria_provided,_conflicting_classifications", 1),
    ("criteria_provided,_single_submitter", 1),
    ("no_assertion_criteria_provided", 0),
    ("no_classification_provided", 0),
    ("no_classifications_from_unflagged_records", 0),
    ("no_classification_for_the_single_variant", 0),
]


class StarMappingTests(_Tmp):
    def test_every_review_status_maps_to_its_stars(self):
        """Why: stars decide what is shown by default (D1); a wrong mapping would show
        single-submitter claims as consensus or hide expert-panel findings."""
        recs = [rec(1, 1000 + i, i + 1, "G", "A", revstat=s)
                for i, (s, _) in enumerate(_STAR_TABLE)]
        vcf, tsv, out = (os.path.join(self.tmp, n) for n in ("v.vcf.gz", "g.tsv", "c.db"))
        make_vcf(vcf, recs)
        make_gencc(tsv, [g("RECA")])
        build_clinvar.build_catalog(vcf, tsv, out, log=lambda *a: None)
        got = dict(catalog_rows(out, "SELECT variation_id, stars FROM variants"))
        for i, (s, stars) in enumerate(_STAR_TABLE):
            self.assertEqual(got[i + 1], stars, s)
        words = dict(catalog_rows(out, "SELECT variation_id, review_status FROM variants"))
        self.assertEqual(words[3], "criteria provided, multiple submitters, no conflicts")

    def test_unknown_review_status_exits_1_and_keeps_the_old_catalog(self):
        """Why: a new ClinVar status string must stop the build (fail loud), not be
        guessed, and a failed build must not damage the catalog being served."""
        vcf, tsv, out = (os.path.join(self.tmp, n) for n in ("v.vcf.gz", "g.tsv", "c.db"))
        make_gencc(tsv, [g("RECA")])
        make_vcf(vcf, [rec(1, 1000, 1, "G", "A")])
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(build_clinvar.main(
                ["--vcf", vcf, "--gencc", tsv, "--out", out]), 0)
        before = _bytes(out)
        for bad in ("criteria_provided,_conflicting_interpretations",
                    "no_interpretation_for_the_single_variant", "something_new"):
            make_vcf(vcf, [rec(1, 1000, 1, "G", "A", revstat=bad)])
            with contextlib.redirect_stderr(io.StringIO()) as err:
                self.assertEqual(build_clinvar.main(
                    ["--vcf", vcf, "--gencc", tsv, "--out", out]), 1, bad)
            self.assertIn(bad, err.getvalue())
            self.assertEqual(_bytes(out), before)
            self.assertFalse(os.path.exists(out + ".tmp"))


class BuilderTests(_Tmp):
    def _build(self, recs, gencc=(), **kw):
        vcf, tsv, out = (os.path.join(self.tmp, n) for n in ("v.vcf.gz", "g.tsv", "c.db"))
        make_vcf(vcf, recs, **kw)
        make_gencc(tsv, list(gencc) or [g("RECA")])
        counts = build_clinvar.build_catalog(vcf, tsv, out, log=lambda *a: None,
                                             built_at=PINNED)
        return out, counts

    def test_selection_rules_and_counters(self):
        """Why: the catalog must hold exactly the D2 set: P/LP (with low-penetrance
        forms) on primary contigs, real ALT (D3), not somatic-only (D9); each drop is
        counted so the real run can be checked against research §2."""
        recs = [
            rec("NT_113878.1", 5, 1, "G", "A"),                              # contig
            rec(1, 100, 2, "T", ".", stars=1),                               # ALT . P/LP
            rec(1, 101, 3, "T", ".", sig="Benign"),                          # ALT . benign
            rec(1, 102, 4, "G", "A", sig="Conflicting_classifications_of_pathogenicity",
                revstat="criteria_provided,_conflicting_classifications"),
            rec(1, 103, 5, "G", "A", sig="risk_factor"),
            rec(1, 104, 6, "G", "A", sig="Pathogenic,_low_penetrance"),
            rec(1, 105, 7, "G", "A", sig="Pathogenic/Likely_pathogenic|risk_factor|"
                                         "drug_response"),
            rec(1, 106, 8, "G", "A", sig="Likely_pathogenic,_low_penetrance"),
            rec(1, 107, 9, "G", "A", sig="Pathogenic/Pathogenic,_low_penetrance|"
                                         "risk_factor"),
            rec(1, 108, 10, "G", "A", origin="2"),                           # somatic only
            rec(1, 109, 11, "G", "A", origin="3"),                           # germ + som
            rec(1, 110, 12, "G", "A", origin=None),                          # absent
            rec(1, 111, 13, "G", "A", origin="34"),                          # som + de novo
            rec(1, 112, 14, "G", "A", sig=None),                             # no CLNSIG
            rec("MT", 8356, 15, "T", "C", gene="MT-TK:4566"),
            rec(1, 113, 16, "G", "A", sig="Likely_pathogenic"),
        ]
        out, c = self._build(recs)
        self.assertEqual((c["dropped_contig"], c["dropped_ref_is_variant"],
                          c["dropped_significance"], c["dropped_somatic"]), (1, 2, 3, 1))
        self.assertEqual(c["ref_is_variant_records"], 1)
        self.assertEqual(c["records_read"], 16)
        rows = {r[0]: r[1:] for r in catalog_rows(
            out, "SELECT variation_id, sig_class, low_penetrance, other_terms, chrom "
                 "FROM variants")}
        self.assertEqual(sorted(rows), [6, 7, 8, 9, 11, 12, 13, 15, 16])
        self.assertEqual(rows[6][:2], ("P", 1))
        self.assertEqual(rows[7][:3], ("P/LP", 0, "risk_factor|drug_response"))
        self.assertEqual(rows[8][:2], ("LP", 1))
        self.assertEqual(rows[9][:3], ("P", 1, "risk_factor"))
        self.assertEqual(rows[16][0], "LP")
        self.assertEqual(rows[15][3], "chrM")
        meta = dict(catalog_rows(out, "SELECT key, value FROM meta"))
        self.assertEqual(meta["clinvar_release"], RELEASE)
        self.assertEqual(meta["ref_is_variant_records"], "1")
        self.assertEqual(meta["schema_version"], "1")
        self.assertEqual(meta["built_at"], PINNED)
        self.assertEqual(json.loads(meta["n_by_stars"])["2"], 9)

    def test_conditions_genes_consequence_and_frequencies(self):
        """Why: MONDO ids drive disease-level inheritance (D4); ids must never be attached
        to the wrong condition when ClinVar's two lists are not aligned."""
        recs = [
            rec(1, 100, 1, "g", "a", gene="RECA:11|RECA-AS1:12",
                cond="Disease_A|not_provided",
                disdb="MONDO:MONDO:0000101,MedGen:C0000101|MedGen:CN517202",
                mc="SO:0001583|missense_variant,SO:0001619|non-coding_transcript_variant,"
                   "SO:0001583|missense_variant", rs="555", af=0.25),
            rec(1, 200, 2, "G", "A", cond="Disease_B|Disease_C",
                disdb="MONDO:MONDO:0000102"),
        ]
        out, _ = self._build(recs)
        conds = catalog_rows(out, "SELECT variant_id, ord, name, mondo, medgen FROM "
                                  "variant_conditions ORDER BY variant_id, ord")
        self.assertEqual(conds, [(1, 0, "Disease A", "MONDO:0000101", "MedGen:C0000101"),
                                 (1, 1, "not_provided", None, "MedGen:CN517202"),
                                 (2, 0, "Disease B", None, None),
                                 (2, 1, "Disease C", None, None)])
        self.assertEqual(catalog_rows(out, "SELECT variant_id, ord, symbol, gene_id FROM "
                                           "variant_genes ORDER BY variant_id, ord")[:2],
                         [(1, 0, "RECA", 11), (1, 1, "RECA-AS1", 12)])
        r = catalog_rows(out, "SELECT ref, alt, rsid, consequence, af_exac FROM variants "
                              "WHERE variation_id=1")[0]
        self.assertEqual(r, ("G", "A", "rs555",
                             "missense_variant,non-coding_transcript_variant", 0.25))

    def test_gencc_filtering(self):
        """Why: D4 uses only Moderate-or-stronger GenCC curations; weaker or unknown
        modes must never drive carrier wording, and an unknown mode title on a row that
        would be used must stop the build rather than be guessed."""
        recs = [rec(1, 100, 1, "G", "A", gene="RECA:1"),
                rec(1, 200, 2, "G", "A", gene="RECB:2")]
        rows = [g("RECA", "Autosomal recessive", "MONDO:0000101", "Moderate"),
                g("RECA", "Autosomal recessive", "MONDO:0000101", "Definitive"),
                g("RECA", "Autosomal dominant", "MONDO:0000109", "Limited"),
                g("RECA", "Weird inheritance", "MONDO:0000108", "Limited"),
                g("RECA", "Unknown", "MONDO:0000107", "Strong"),
                g("RECB", "X-linked recessive", "Orphanet:123", "Strong", "2026-12-01"),
                g("NOTINCATALOG", "Autosomal dominant", "MONDO:0000001", "Strong")]
        out, c = self._build(recs, gencc=rows)
        got = catalog_rows(out, "SELECT gene, mondo, moi, strength FROM gencc ORDER BY gene")
        self.assertEqual(got, [("RECA", "MONDO:0000101", "AR", "Definitive"),
                               ("RECB", None, "XL", "Strong")])
        self.assertEqual(c["gencc_run_date"], "2026-12-01")
        self.assertEqual(c["genes_with_gencc"], 2)
        rows.append(g("RECA", "Weird inheritance", "MONDO:0000106", "Strong"))
        with self.assertRaises(build_clinvar.BuildError) as cm:
            self._build(recs, gencc=rows)
        self.assertIn("Weird inheritance", str(cm.exception))

    def test_gencc_missing_column_fails(self):
        """Why: a changed GenCC export must fail loud, not load empty inheritance."""
        vcf, tsv, out = (os.path.join(self.tmp, n) for n in ("v.vcf.gz", "g.tsv", "c.db"))
        make_vcf(vcf, [rec(1, 100, 1, "G", "A")])
        make_gencc(tsv, [g("RECA")], columns=("gene_symbol", "moi_title"))
        with self.assertRaises(build_clinvar.BuildError) as cm:
            build_clinvar.build_catalog(vcf, tsv, out, log=lambda *a: None)
        self.assertIn("disease_curie", str(cm.exception))

    def test_header_failures(self):
        """Why: a GRCh38 file or a changed INFO set would silently mis-join or mis-read;
        the builder must refuse it."""
        for kw, needle in ((dict(reference="GRCh38"), "GRCh37"),
                           (dict(info_ids=[i for i in build_clinvar._REQUIRED_INFO
                                           if i != "ORIGIN"]), "ORIGIN"),
                           (dict(file_date="20261208"), "fileDate")):
            with self.assertRaises(build_clinvar.BuildError) as cm:
                self._build([rec(1, 100, 1, "G", "A")], **kw)
            self.assertIn(needle, str(cm.exception))

    def test_zero_rows_kept_fails(self):
        """Why: an empty catalog would answer every genome with "no findings"."""
        with self.assertRaises(build_clinvar.BuildError):
            self._build([rec(1, 100, 1, "G", "A", sig="Benign")])

    def test_idempotent_rebuild(self):
        """Why: re-running the build with the same inputs must give the same catalog."""
        recs = [rec(1, 100, 1, "G", "A"), rec(2, 200, 2, "C", "T", gene="RECB:2")]
        out, _ = self._build(recs)
        with closing(sqlite3.connect(out)) as c:
            first = list(c.iterdump())
        out, _ = self._build(recs)
        with closing(sqlite3.connect(out)) as c:
            self.assertEqual(list(c.iterdump()), first)


class BuilderCliTests(_Tmp):
    def _inputs(self):
        vcf, tsv, out = (os.path.join(self.tmp, n) for n in ("v.vcf.gz", "g.tsv", "c.db"))
        make_vcf(vcf, [rec(1, 100, 1, "G", "A")])
        make_gencc(tsv, [g("RECA")])
        return vcf, tsv, out

    def _main(self, argv):
        with contextlib.redirect_stderr(io.StringIO()), \
                contextlib.redirect_stdout(io.StringIO()):
            return build_clinvar.main(argv)

    def test_exit_codes(self):
        """Why: deploy scripts branch on 0 built / 1 failure / 2 usage."""
        vcf, tsv, out = self._inputs()
        self.assertEqual(self._main([]), 2)
        self.assertEqual(self._main(["--vcf", vcf]), 2)
        self.assertEqual(self._main(["--vcf", vcf, "--download", "--gencc", tsv]), 2)
        self.assertEqual(self._main(["--vcf", vcf + ".nope", "--gencc", tsv]), 2)
        self.assertEqual(self._main(["--vcf", vcf, "--gencc", tsv, "--out", out]), 0)
        with open(vcf, "wb") as fh:
            fh.write(b"not gzip at all")
        self.assertEqual(self._main(["--vcf", vcf, "--gencc", tsv, "--out", out]), 1)

    def test_local_md5(self):
        """Why: a corrupted download must not become the catalog; the sibling .md5 is
        checked when present and skipped (not failed) when absent."""
        vcf, tsv, out = self._inputs()
        self.assertEqual(self._main(["--vcf", vcf, "--gencc", tsv, "--out", out]), 0)
        before = _bytes(out)
        with open(vcf + ".md5", "w") as fh:
            fh.write("0" * 32 + "  v.vcf.gz\n")
        self.assertEqual(self._main(["--vcf", vcf, "--gencc", tsv, "--out", out]), 1)
        self.assertEqual(_bytes(out), before)
        with open(vcf + ".md5", "w") as fh:
            fh.write(build_clinvar.file_md5(vcf) + "  v.vcf.gz\n")
        self.assertEqual(self._main(["--vcf", vcf, "--gencc", tsv, "--out", out]), 0)

    def test_download_path_checks_md5(self):
        """Why: the download path must verify the .md5 too; urlopen is patched so no
        real network call can happen silently."""
        vcf, tsv, out = self._inputs()
        self.assertEqual(self._main(["--vcf", vcf, "--gencc", tsv, "--out", out]), 0)
        before = _bytes(out)
        vcf_bytes, tsv_bytes = _bytes(vcf), _bytes(tsv)

        def server(md5_body):
            def urlopen(req, timeout=None):
                url = req.full_url if hasattr(req, "full_url") else req
                if url.endswith(".md5"):
                    return io.BytesIO(md5_body)
                return io.BytesIO(vcf_bytes if "clinvar" in url else tsv_bytes)
            return urlopen
        work = os.path.join(self.tmp, "work")
        bad = mock.MagicMock(side_effect=server(b"f" * 32 + b"  clinvar.vcf.gz\n"))
        with mock.patch("build_clinvar.urllib.request.urlopen", bad):
            self.assertEqual(self._main(["--download", "--download-gencc", "--out", out,
                                         "--workdir", work]), 1)
        self.assertTrue(bad.called)
        self.assertEqual(_bytes(out), before)
        good_md5 = hashlib.md5(vcf_bytes).hexdigest().encode() + b"  clinvar.vcf.gz\n"
        good = mock.MagicMock(side_effect=server(good_md5))
        with mock.patch("build_clinvar.urllib.request.urlopen", good):
            self.assertEqual(self._main(["--download", "--download-gencc", "--out", out,
                                         "--workdir", work]), 0)
        self.assertEqual(good.call_count, 3)
        self.assertEqual(dict(catalog_rows(out, "SELECT key, value FROM meta"))[
            "source_file"], "clinvar.vcf.gz")         # rebuilt from the downloaded file


# ═══ ACMG list file ═══════════════════════════════════════════════════════════
class AcmgFileTests(_Tmp):
    def test_shipped_list_has_exactly_84_genes_in_closed_sets(self):
        """Why: D6, the ACMG SF v3.3 list is 84 genes; a dropped or duplicated gene
        changes what is called reportable."""
        with open(clinical.ACMG_PATH) as fh:
            data = json.load(fh)
        syms = [x["gene"] for x in data["genes"]]
        self.assertEqual(len(syms), 84)
        self.assertEqual(len(set(syms)), 84)
        self.assertEqual(data["version"], "3.3")
        for x in data["genes"]:
            self.assertIn(x["rule"], clinical.ACMG_RULES, x["gene"])
            self.assertIn(x["inheritance"], clinical.ACMG_INHERITANCE, x["gene"])
        rules = {x["gene"]: x["rule"] for x in data["genes"]}
        inh = {x["gene"]: x["inheritance"] for x in data["genes"]}
        self.assertEqual([s for s, r in rules.items() if r == "specific_variant_homozygous"],
                         ["HFE"])
        self.assertEqual(rules["TTN"], "truncating_only")
        self.assertEqual(rules["LMNA"], "any_plp_missense_needs_evidence")
        self.assertEqual(sorted(s for s, r in rules.items() if r == "two_plp_variants"),
                         sorted(["MUTYH", "CASQ2", "TRDN", "BTD", "CYP27A1", "GAA",
                                 "RPE65", "ATP7B"]))
        self.assertEqual(sorted(s for s, r in rules.items() if r == "xl_any_plp"),
                         ["GLA", "OTC"])
        self.assertEqual(rules["ABCD1"], "xl_not_single_het")
        self.assertEqual((inh["LDLR"], inh["APOB"], inh["PCSK9"]), ("SD", "AD", "AD"))
        hfe = next(x for x in data["genes"] if x["gene"] == "HFE")["variant"]
        self.assertEqual((hfe["chrom"], hfe["pos"], hfe["ref"], hfe["alt"], hfe["rsid"]),
                         ("chr6", 26093141, "G", "A", "rs1800562"))
        acmg = clinical._load_acmg()
        self.assertIsNotNone(acmg)
        self.assertEqual(len(acmg.genes), 84)

    def test_corrupt_or_missing_file_degrades_without_raising(self):
        """Why: a bad bundled file must not take the tool (or the server import) down;
        it degrades to "ACMG status not shown"."""
        bad = os.path.join(self.tmp, "acmg.json")
        cases = ["{not json", json.dumps({"version": "3.3", "citation": {"text": "x"},
                                          "genes": [{"gene": "A", "phenotype": "p",
                                                     "inheritance": "XX", "rule": "any_plp",
                                                     "added": "1.0"}]})]
        for text in cases:
            with open(bad, "w") as fh:
                fh.write(text)
            os.utime(bad, None)
            clinical._ACMG_CACHE = None
            with mock.patch.object(clinical, "ACMG_PATH", bad), \
                    self.assertLogs("genoscope.acmg", "ERROR"):
                self.assertIsNone(clinical._load_acmg())
        clinical._ACMG_CACHE = None
        with mock.patch.object(clinical, "ACMG_PATH", bad + ".missing"), \
                self.assertLogs("genoscope.acmg", "ERROR"):
            self.assertIsNone(clinical._load_acmg())
        clinical._ACMG_CACHE = None


# ═══ Part B: pure logic ═══════════════════════════════════════════════════════
_MODES = ("AD", "AR", "SD", "XL", "MT", "DG", "YL")
_ZYG = ("heterozygous", "homozygous", "hemizygous", "haploid", "half_call")


def _subsets(items):
    for n in range(len(items) + 1):
        yield from (frozenset(c) for c in itertools.combinations(items, n))


_AR, _AD, _XL = {"AR"}, {"AD"}, {"XL"}
_E = set()
# Hand-written expectations from the spec's interpretation table (rows 1-10, first match
# wins): (chrom class, zygosity, M, G, partner, low_penetrance, expected token).
_EXPECTED = [
    ("A", "heterozygous", _AR, _AR, False, 1, "risk_allele_low_penetrance"),
    ("Mt", "homozygous", {"MT"}, {"MT"}, False, 1, "risk_allele_low_penetrance"),
    ("Mt", "haploid", {"MT"}, {"MT"}, False, 0, "mitochondrial_variant"),
    ("Mt", "heterozygous", _AR, _AR, True, 0, "mitochondrial_variant"),
    ("X", "hemizygous", _XL, _XL, False, 0, "x_linked_hemizygous"),
    ("X", "haploid", _E, _E, False, 0, "x_linked_hemizygous"),
    ("X", "hemizygous", _AR, _AR, True, 0, "x_linked_hemizygous"),
    ("X", "heterozygous", _XL, _XL, False, 0, "x_linked_heterozygous"),
    ("X", "half_call", _XL, _XL, True, 0, "x_linked_heterozygous"),
    ("X", "heterozygous", _AR, _AR, False, 0, "inheritance_not_determined"),
    ("X", "homozygous", _XL, _XL, False, 0, "consistent_with_affected"),
    ("X", "homozygous", _AR, _AR, False, 0, "consistent_with_affected"),
    ("X", "heterozygous", _AD, _AD, False, 0, "dominant_variant_present"),
    ("A", "heterozygous", _AR, _AR, True, 0, "two_variants_phase_unknown"),
    ("A", "half_call", _AR, _AR, True, 0, "two_variants_phase_unknown"),
    ("A", "heterozygous", _AD, _AD, True, 0, "dominant_variant_present"),
    ("A", "heterozygous", _E, {"AD", "AR"}, True, 0, "two_variants_phase_unknown"),
    ("A", "homozygous", _AR, _AR, True, 0, "consistent_with_affected"),
    ("A", "homozygous", _AR, _AR, False, 0, "consistent_with_affected"),
    ("A", "homozygous", {"AD", "AR"}, {"AD", "AR"}, False, 0, "consistent_with_affected"),
    ("A", "hemizygous", _AR, _AR, False, 0, "consistent_with_affected"),
    ("A", "homozygous", _XL, _XL, False, 0, "inheritance_not_determined"),
    ("A", "heterozygous", _AD, _AD, False, 0, "dominant_variant_present"),
    ("A", "heterozygous", {"SD"}, {"SD", "AR"}, False, 0, "dominant_variant_present"),
    ("A", "heterozygous", _E, _AD, False, 0, "dominant_variant_present"),
    ("A", "heterozygous", _E, {"AD", "SD"}, False, 0, "dominant_variant_present"),
    ("A", "homozygous", _AD, _AD, False, 0, "dominant_variant_present"),
    ("A", "haploid", _AD, _AD, True, 0, "dominant_variant_present"),
    ("A", "heterozygous", _AR, _AR, False, 0, "carrier"),
    ("A", "heterozygous", _AR, {"AR", "XL"}, False, 0, "inheritance_not_determined"),
    ("A", "heterozygous", _AR, {"AR", "AD"}, False, 0,
     "single_variant_recessive_or_dominant_unclear"),
    ("A", "heterozygous", {"AD", "AR"}, {"AD", "AR"}, False, 0,
     "single_variant_recessive_or_dominant_unclear"),
    ("A", "half_call", _E, {"AD", "AR"}, False, 0,
     "single_variant_recessive_or_dominant_unclear"),
    ("A", "heterozygous", _E, _AR, False, 0, "inheritance_not_determined"),
    ("A", "half_call", _AR, _AR, False, 0, "inheritance_not_determined"),
    ("A", "homozygous", _E, {"AD", "AR"}, False, 0, "inheritance_not_determined"),
    ("A", "heterozygous", _E, _E, False, 0, "inheritance_not_determined"),
    ("A", "heterozygous", {"MT"}, {"MT"}, False, 0, "inheritance_not_determined"),
    ("A", "heterozygous", {"DG"}, {"DG"}, False, 0, "inheritance_not_determined"),
]


class InterpretationTests(unittest.TestCase):
    def test_table_is_total_over_the_cross_product(self):
        """Why: the interpretation is the product's main honesty risk; every combination
        of chromosome, zygosity, modes, partner and low penetrance must give exactly one
        token from the closed vocabulary, and "carrier" only where row 8 can apply (D5)."""
        n = 0
        for G in _subsets(_MODES):
            for M in _subsets(sorted(G)):
                for cc, z, partner, lp in itertools.product(
                        ("A", "X", "Mt"), _ZYG, (False, True), (0, 1)):
                    got = interpret(cc, z, M, G, partner, lp)
                    self.assertIn(got, INTERPRETATION_TEXT)
                    if got == "carrier":      # necessary conditions of row 8 (D5)
                        self.assertTrue(z == "heterozygous" and cc == "A" and not lp
                                        and M and G <= {"AR"},
                                        (cc, z, sorted(M), sorted(G), partner, lp))
                    n += 1
        self.assertEqual(n, 3 ** 7 * 3 * 5 * 4)

    def test_hand_written_expectations(self):
        """Why: an independent, hand-written reading of the spec table (not a restatement
        of the code) for every row, the row precedence and the boundaries."""
        for cc, z, M, G, partner, lp, want in _EXPECTED:
            self.assertEqual(interpret(cc, z, M, G, partner, lp), want,
                             (cc, z, sorted(M), sorted(G), partner, lp))
        self.assertEqual({row[-1] for row in _EXPECTED}, set(INTERPRETATION_TEXT))

    def test_named_special_cases(self):
        """Why: these are the readings most likely to be gotten wrong (spec test 21)."""
        AD_AR = {"AD", "AR"}
        # two copies in a mixed gene with no recessive matched condition: row 10, not 9
        self.assertEqual(interpret("A", "homozygous", set(), AD_AR, False, 0),
                         "inheritance_not_determined")
        self.assertEqual(interpret("A", "homozygous", {"AD"}, AD_AR, False, 0),
                         "dominant_variant_present")
        # chrX 1/1 in a female with an X-linked condition
        self.assertEqual(interpret("X", "homozygous", {"XL"}, {"XL"}, False, 0),
                         "consistent_with_affected")
        # het on X (male or undetermined: the zygosity is the same string)
        self.assertEqual(interpret("X", "heterozygous", {"XL"}, {"XL"}, False, 0),
                         "x_linked_heterozygous")
        # MT mode on a nuclear gene
        self.assertEqual(interpret("A", "heterozygous", {"MT"}, {"MT"}, False, 0),
                         "inheritance_not_determined")
        # D5: matched condition AR but the gene also has a dominant condition
        self.assertEqual(interpret("A", "heterozygous", {"AR"}, AD_AR, False, 0),
                         "single_variant_recessive_or_dominant_unclear")
        self.assertEqual(interpret("A", "heterozygous", {"AR"}, {"AR"}, False, 0), "carrier")
        self.assertEqual(interpret("A", "half_call", {"AR"}, {"AR"}, False, 0),
                         "inheritance_not_determined")

    def test_the_word_carrier_appears_only_in_row_8(self):
        """Why: D5, "carrier" reassures; it may appear only where the gene has no
        dominant condition. Every other fixed text must avoid it."""
        for tok, text in INTERPRETATION_TEXT.items():
            self.assertEqual("carrier" in text.lower(), tok == "carrier", tok)
        others = [t for t in CAVEAT_TEXT.values() if t] + list(RULE_NOTES.values()) + [
            clinical.STATEMENT, clinical.SOURCE_NOTE, clinical.SENSITIVE_NOTE,
            clinical.SENSITIVE_GENE_QUERY_NOTE, clinical.ACMG_DEGRADED_NOTE,
            clinical.NO_GENCC_NOTE, clinical.NON_WGS_NOTE, *CANNOT_SEE,
            *clinical.REVIEW_STATUS_PLAIN.values()]
        for t in others:
            self.assertNotIn("carrier", t.lower(), t)


# ─── D25: fixed texts, copied from spec.md as literals ───────────────────────
# O14 keeps the fixed result text and puts confirmation in the host guidance.
_LIT_STATEMENT = (
    "ClinVar release {date}. Whole-genome sequencing calls matched by position and "
    "alleles to ClinVar's pathogenic and likely pathogenic variants.")
_LIT_CANNOT_SEE = [
    ("Copy-number and structural variants (deletions or duplications of whole exons "
     "or genes)."),
    ("Repeat expansions (for example Huntington's disease)."),
    ("Sites where the reference genome itself carries the variant: not assessed in "
     "this version (factor V Leiden is the best-known example)."),
    ("Regions that short reads call poorly (for example the CFTR poly-T region, the "
     "homopolymer and pseudogene regions)."),
    ("Variants ClinVar has not classified, classified as uncertain or conflicting, or "
     "that are not yet known are not shown."),
]
_LIT_INTERPRETATION = [
    ("ClinVar records this variant as pathogenic with low penetrance: many people who "
     "have it never develop the condition. The number of copies and the modes of "
     "inheritance are listed beside it."),
    ("This is a variant in mitochondrial DNA, which is inherited from the mother. How "
     "many of the mitochondrial copies carry it (heteroplasmy) was not measured."),
    ("Only one X chromosome copy is present at this position. For a variant linked to "
     "an X-linked condition, one copy is usually enough for the condition to show."),
    ("A single copy of a variant on the X chromosome, linked to an X-linked "
     "condition. In a person with two X chromosomes, expression varies and can be "
     "absent or mild; a single copy in a person with one X chromosome is unexpected "
     "and the call should be rechecked."),
    ("Two different pathogenic or likely pathogenic variants were found in this gene. "
     "They could be on the same copy of the gene or on different copies, and "
     "short-read data cannot tell which. Only if they are on different copies is the "
     "person likely to be affected by a recessive condition."),
    ("Two copies (or the only X copy) of a variant ClinVar links to a recessive or "
     "X-linked condition. This is consistent with the condition being present."),
    ("One copy is enough to be associated with the condition. Whether, when and how "
     "severely it shows (penetrance) varies from person to person."),
    ("A carrier finding: one copy of a variant linked to a recessive condition, in a "
     "gene with no dominant condition recorded. A single copy usually causes no "
     "condition. It matters for family planning."),
    ("This gene is linked to both recessive and dominant conditions, so a single copy "
     "may have no effect or may be relevant to health; these data cannot tell which. "
     "The modes of inheritance are listed beside the finding."),
    ("The modes of inheritance found for this gene (listed beside the finding, if "
     "any) do not allow a reading of this call: none are recorded, or they are ones "
     "this tool does not interpret, or they do not say which one applies to this "
     "variant, or the call is uncertain. No claim is made about whether one copy "
     "matters."),
]
_LIT_SENTENCES = {
    "low_confidence_call": (
        "The call has weak support (low read depth, low genotype quality or a failed "
        "filter)."),
    "low_penetrance": (
        "ClinVar marks this variant as low penetrance: many people who have it never "
        "develop the condition."),
    "common_variant": (
        "ClinVar's population data put this variant at 1% or more: it is either a "
        "known low-penetrance allele or a doubtful classification."),
    "heteroplasmy": (
        "Mitochondrial variants can be present in only some copies; a diploid-style "
        "genotype may understate or overstate the true level."),
    "x_het_in_male": (
        "Two different alleles were called on the X chromosome in a genome inferred "
        "male; outside the pseudoautosomal regions that is implausible, so the call "
        "should be rechecked."),
    "half_call": (
        "One copy of the variant was seen and the other allele was not called, so the "
        "number of copies is uncertain."),
    "multi_allelic_gt": (
        "The genotype at this site also carries another alternative allele; one copy "
        "of this variant is reported."),
    "partner_below_min_stars": (
        "Another variant in this gene has fewer stars than min_stars, so it is not "
        "shown as a finding; it still counts for the two-variant reading and its "
        "ClinVar id is listed."),
    "partner_call_low_confidence": (
        "The other variant in this gene has a low-confidence call, so the two-variant "
        "reading is uncertain."),
    "single_submitter": (
        "A single submitter classified this variant using published criteria (1 "
        "star); one claim is weaker evidence than several labs agreeing."),
    "condition_not_specified": (
        "No submitter named a specific condition for this classification."),
    "any_plp": (
        "For this gene ACMG SF reports any pathogenic or likely pathogenic variant."),
    "any_plp_missense_needs_evidence": (
        "For this gene ACMG SF reports a missense-only variant only with supporting "
        "evidence of heart disease, which these data cannot show."),
    "truncating_only": (
        "For this gene ACMG SF reports only truncating variants (frameshift, nonsense "
        "or canonical splice site); this variant is not one."),
    "two_plp_variants": (
        "For this recessive gene ACMG SF reports only two pathogenic or likely "
        "pathogenic variants, or two copies of one; a single copy is not reportable."),
    "xl_any_plp": (
        "For this X-linked gene ACMG SF reports hemizygous, homozygous and "
        "heterozygous variants."),
    "xl_not_single_het": (
        "For this X-linked gene ACMG SF does not report a single heterozygous "
        "variant."),
    "specific_variant_homozygous": (
        "For this gene ACMG SF reports only two copies of one specific variant "
        "(p.C282Y, NM_000410.3:c.845G>A); other variants and a single copy are not "
        "reportable."),
}
_LIT_ROW_TOKENS = ["risk_allele_low_penetrance", "mitochondrial_variant",
                   "x_linked_hemizygous", "x_linked_heterozygous",
                   "two_variants_phase_unknown", "consistent_with_affected",
                   "dominant_variant_present", "carrier",
                   "single_variant_recessive_or_dominant_unclear",
                   "inheritance_not_determined"]
_LIT_SENSITIVE_NOTE = (
    "{n} finding(s) in genes that carry a second opt-in were not shown.")
_LIT_SENSITIVE_GENE_QUERY_NOTE = (
    "Findings in this gene are shown only with include_sensitive=True.")
_LIT_DOCSTRING = ("A missing finding was not detected by this method: `cannot_see` "
                  "lists what it misses.")


class FixedTextLiteralTests(unittest.TestCase):
    """D25: the wording people read about their health is pinned to the spec's literal
    text; a silent edit of any of it must fail here, not pass by comparing the module
    with itself."""

    def test_statement_and_cannot_see(self):
        self.assertEqual(clinical.STATEMENT, _LIT_STATEMENT)
        self.assertEqual(list(CANNOT_SEE), _LIT_CANNOT_SEE)

    def test_every_interpretation_row(self):
        self.assertEqual(list(INTERPRETATION_TEXT), _LIT_ROW_TOKENS)
        for token, text in zip(_LIT_ROW_TOKENS, _LIT_INTERPRETATION):
            self.assertEqual(INTERPRETATION_TEXT[token], text, token)

    def test_every_caveat_and_rule_note(self):
        caveats = {k: v for k, v in _LIT_SENTENCES.items() if k not in RULE_NOTES}
        self.assertEqual(CAVEAT_TEXT, {**caveats, "acmg_rule_note": None})
        self.assertEqual(list(CAVEAT_TEXT)[:-1], list(caveats))      # fixed order
        self.assertEqual(RULE_NOTES, {k: v for k, v in _LIT_SENTENCES.items()
                                      if k in RULE_NOTES})
        self.assertEqual(len(RULE_NOTES), 7)
        self.assertEqual(clinical.NO_CONSEQUENCE_NOTE, D22_NOTE)
        self.assertEqual(clinical.RECESSIVE_CONDITION_NOTE, D21_NOTE)
        self.assertEqual(clinical.FILTERED_SENSITIVE_NOTE, D18_SENTENCE)
        self.assertEqual(clinical.SENSITIVE_NOTE, _LIT_SENSITIVE_NOTE)
        self.assertEqual(clinical.SENSITIVE_GENE_QUERY_NOTE, _LIT_SENSITIVE_GENE_QUERY_NOTE)

    def test_docstring_says_what_a_missing_finding_means(self):
        """Why: the one fact about the method a caller must not lose: "nothing returned"
        is "not detected by this method", and `cannot_see` says what it misses."""
        tools = {t.name: t for t in run(mcp.list_tools())}
        self.assertIn(_LIT_DOCSTRING,
                      " ".join(tools["clinical_variants"].description.split()))


class ClinicalGuidanceTests(unittest.TestCase):
    def test_description_explains_the_evidence_and_recommends_confirmation(self):
        tools = {t.name: t for t in run(mcp.list_tools())}
        description = " ".join(tools["clinical_variants"].description.split())
        self.assertIn("Distinguish the observed call from ClinVar's classification", description)
        self.assertIn("confirming health decisions with a qualified clinician", description)
        self.assertIn("appropriate testing", description)
        self.assertNotIn("no need to confirm", description.lower())

    def test_what_describes_the_data_is_still_said(self):
        """Keep method limitations and per-call quality in the actual result."""
        self.assertEqual(len(CANNOT_SEE), 5)
        self.assertIn("low read depth", CAVEAT_TEXT["low_confidence_call"])
        self.assertIn("low penetrance", INTERPRETATION_TEXT["risk_allele_low_penetrance"])
        self.assertIn("uncertain", CAVEAT_TEXT["partner_call_low_confidence"])


class GenotypeTests(unittest.TestCase):
    def test_parse_gt(self):
        """Why: zygosity is the number of copies the person carries; a wrong parse turns
        a single copy into two (or a no-call into a finding)."""
        cases = {"1/1": ("homozygous", [], False), "1|1": ("homozygous", [], False),
                 "0/1": ("heterozygous", [], False), "1/0": ("heterozygous", [], False),
                 "0|1": ("heterozygous", [], False), "1": ("haploid", [], False),
                 "./1": ("half_call", ["half_call"], False),
                 "1/.": ("half_call", ["half_call"], False),
                 "1/2": ("heterozygous", ["multi_allelic_gt"], False),
                 "0/0": (None, [], False), "0/2": (None, [], False),
                 "2/2": (None, [], False), "./.": (None, [], True),
                 "./0": (None, [], True), "0/.": (None, [], True), ".": (None, [], True),
                 None: (None, [], True)}
        for gt, want in cases.items():
            self.assertEqual(parse_gt(gt), want, gt)

    def test_chrom_class_and_par(self):
        """Why: the hemizygous wording applies only outside the pseudoautosomal regions."""
        self.assertEqual(chrom_class("chrX", 50_000_000), "X")
        self.assertEqual(chrom_class("chrX", 100_000), "A")          # PAR1
        self.assertEqual(chrom_class("chrX", 155_000_000), "A")      # PAR2
        self.assertEqual(chrom_class("chrM", 8356), "Mt")
        self.assertEqual(chrom_class("chr7", 1), "A")
        self.assertEqual(chrom_class("chrY", 3_000_000), "A")


class AcmgRuleTests(unittest.TestCase):
    def ctx(self, cons=(), zyg="heterozygous", partner=False, loc=("chr1", 1, "G", "A")):
        return {"consequence": set(cons), "zygosity": zyg, "has_partner": partner,
                "chrom": loc[0], "pos": loc[1], "ref": loc[2], "alt": loc[3]}

    def test_each_rule(self):
        """Why: ACMG reportability decides ordering and `acmg_reportable`; each rule in
        the closed set must behave as the ACMG footnotes say (research §4)."""
        R = acmg_rule_met
        self.assertTrue(R("any_plp", {}, self.ctx()))
        lm = "any_plp_missense_needs_evidence"
        self.assertIsNone(R(lm, {}, self.ctx(["missense_variant"])))
        self.assertTrue(R(lm, {}, self.ctx(["missense_variant", "splice_donor_variant"])))
        self.assertTrue(R(lm, {}, self.ctx(["frameshift_variant"])))
        tt = "truncating_only"
        for c in ("frameshift_variant", "nonsense", "stop_gained", "splice_donor_variant",
                  "splice_acceptor_variant"):
            self.assertTrue(R(tt, {}, self.ctx([c])), c)
        self.assertFalse(R(tt, {}, self.ctx(["missense_variant"])))
        self.assertFalse(R(tt, {}, self.ctx([])))
        two = "two_plp_variants"
        self.assertFalse(R(two, {}, self.ctx()))
        self.assertTrue(R(two, {}, self.ctx(zyg="homozygous")))
        self.assertTrue(R(two, {}, self.ctx(partner=True)))
        for z in ("heterozygous", "hemizygous", "homozygous"):
            self.assertTrue(R("xl_any_plp", {}, self.ctx(zyg=z)), z)
        xs = "xl_not_single_het"
        self.assertFalse(R(xs, {}, self.ctx()))
        self.assertTrue(R(xs, {}, self.ctx(zyg="hemizygous")))
        self.assertTrue(R(xs, {}, self.ctx(zyg="homozygous")))
        self.assertTrue(R(xs, {}, self.ctx(partner=True)))
        hfe = {"variant": {"chrom": "chr6", "pos": 26093141, "ref": "G", "alt": "A"}}
        c282y = ("chr6", 26093141, "G", "A")
        sv = "specific_variant_homozygous"
        self.assertTrue(R(sv, hfe, self.ctx(zyg="homozygous", loc=c282y)))
        self.assertFalse(R(sv, hfe, self.ctx(zyg="heterozygous", loc=c282y)))
        self.assertFalse(R(sv, hfe, self.ctx(zyg="homozygous", partner=True,
                                             loc=("chr6", 26091179, "C", "G"))))


class MiscPureTests(unittest.TestCase):
    def test_common_variant_threshold(self):
        """Why: D11, a P/LP record at >= 1% in the population is flagged; the threshold
        must be exactly 1%."""
        self.assertTrue(is_common((0.01, None, None)))
        self.assertTrue(is_common((None, 0.2, 0.001)))
        self.assertFalse(is_common((0.0099, None, None)))
        self.assertFalse(is_common((None, None, None)))

    def test_caveats_keep_the_fixed_order(self):
        """Why: a fixed order keeps responses stable and comparable."""
        self.assertEqual(caveats_for(["acmg_rule_note", "single_submitter",
                                      "low_confidence_call"]),
                         ["low_confidence_call", "single_submitter", "acmg_rule_note"])
        with self.assertRaises(ValueError):
            caveats_for(["made_up"])

    def test_call_strings_match_the_worked_examples(self):
        """Why: `next` and held-back calls are copied by models verbatim; they must keep
        the caller's own choices and change exactly one gate (spec Gates item 4).

        D29 inverts which value of the gate a string carries. The strings are built from
        the caller's NON-default arguments and `include_sensitive` now defaults to True,
        so the value worth writing is `include_sensitive=False` -- the caller closing the
        gate -- and the call that opens it again is the default call with that argument
        dropped. A string still telling a reader to pass `include_sensitive=True` would
        name the default and change nothing."""
        base = dict(clinical._DEFAULTS)
        self.assertEqual(sorted(base), sorted(
            ["gene", "acmg_only", "min_stars", "include_sensitive",
             "show_withheld_condition_names"]))
        self.assertIs(base["include_sensitive"], True)          # D29
        self.assertEqual(base["min_stars"], 1)                  # 2026-12-13: the floor
        # The star bar sits on the floor by default, so the call that shows what a raised
        # bar held back writes nothing about stars -- naming min_stars=1 would be naming
        # the default. A caller who raised the bar is handed the plain default call back.
        self.assertEqual(held_back_call(base, {"min_stars": 1}),
                         "clinical_variants()")
        self.assertEqual(held_back_call(dict(base, min_stars=3), {"min_stars": 1}),
                         "clinical_variants()")
        # the open default writes nothing about the gate, in either direction
        self.assertEqual(held_back_call(base, {"include_sensitive": True}),
                         "clinical_variants()")
        # a caller who closed the gate: their own choice is kept on the stars call, and
        # the call that shows the hidden findings is the plain default call
        shut = dict(base, include_sensitive=False)
        self.assertEqual(held_back_call(shut, {"min_stars": 1}),
                         "clinical_variants(include_sensitive=False)")
        self.assertEqual(held_back_call(shut, {"include_sensitive": True}),
                         "clinical_variants()")
        hfe = dict(shut, gene="HFE", min_stars=3)
        self.assertEqual(held_back_call(hfe, {"min_stars": 1}),
                         "clinical_variants(gene='HFE', include_sensitive=False)")
        self.assertEqual(held_back_call(hfe, {"include_sensitive": True}),
                         "clinical_variants(gene='HFE', min_stars=3)")
        acmg = dict(shut, acmg_only=True)
        self.assertEqual(held_back_call(acmg, {"min_stars": 1}),
                         "clinical_variants(acmg_only=True, include_sensitive=False)")
        self.assertEqual(held_back_call(acmg, {"include_sensitive": True}),
                         "clinical_variants(acmg_only=True)")
        # D28: the narrow opt-in is written last, so every example above is unchanged by
        # it, and a response built with it points at calls that keep it. Since D29 that
        # opt-in only does anything on a gate-closed call, so that is the caller shown
        # here -- and the sensitive call drops both the gate and nothing else.
        narrow = dict(shut, show_withheld_condition_names=True)
        self.assertEqual(held_back_call(narrow, {"min_stars": 1}),
                         "clinical_variants(include_sensitive=False, "
                         "show_withheld_condition_names=True)")
        self.assertEqual(held_back_call(narrow, {"include_sensitive": True}),
                         "clinical_variants(show_withheld_condition_names=True)")

    def test_lower_case_gene_is_echoed_as_given(self):
        """Why: the spec writes the caller's string as given; rewriting it would change
        what the person typed (string construction only; matching is a Part C test)."""
        a = {"gene": "hfe", "acmg_only": False, "min_stars": 2, "include_sensitive": True}
        for s in (held_back_call(a, {"min_stars": 1}),
                  held_back_call(a, {"include_sensitive": True})):
            self.assertIn("gene='hfe'", s)
            self.assertNotIn("HFE", s)


# ═══ Part C: the tool ═════════════════════════════════════════════════════════
def _ar(gene, mondo):
    return g(gene, "Autosomal recessive", mondo)


C282Y = ("6", 26093141, "G", "A")
W_GENCC = [
    _ar("RECA", "MONDO:0000101"), _ar("RECB", "MONDO:0000102"),
    g("DOMA", "Autosomal dominant", "MONDO:0000103"),
    g("MIXA", "Autosomal dominant", "MONDO:0000201"), _ar("MIXA", "MONDO:0000202"),
    g("MIXB", "Autosomal dominant", "MONDO:0000211"), _ar("MIXB", "MONDO:0000212"),
    _ar("HFE", "MONDO:0021001"), _ar("RECD", "MONDO:0000104"), _ar("RECE", "MONDO:0000105"),
    _ar("RECH", "MONDO:0000106"), _ar("RECI", "MONDO:0000107"), _ar("RECK", "MONDO:0000108"),
    _ar("RECN", "MONDO:0000109"), _ar("RECQ", "MONDO:0000110"),
    g("MT-TK", "Mitochondrial", "MONDO:0000300"),
    g("APC", "Autosomal dominant", "MONDO:0021055"),
    g("BRCA2", "Autosomal dominant", "MONDO:0700269"), _ar("BRCA2", "MONDO:0011584"),
]


def _dz(mondo, name="Disease"):
    return dict(cond=name, disdb=f"MONDO:MONDO:{mondo},MedGen:C{mondo}")


W_RECORDS = [
    rec(1, 1000, 1, "G", "A", gene="RECA:1", rs="1001", **_dz("0000101", "Reca_disease")),
    rec(1, 2000, 2, "C", "T", gene="RECB:2", **_dz("0000102")),
    rec(5, 112175000, 3, "C", "T", gene="APC:324", mc="SO:0001587|nonsense",
        **_dz("0021055", "Familial_adenomatous_polyposis_1")),
    rec(1, 4000, 4, "A", "G", gene="DOMA:4", stars=3, **_dz("0000103")),
    rec(1, 5000, 5, "G", "T", gene="MIXA:5", **_dz("0000202")),
    rec(1, 5500, 6, "G", "T", gene="MIXB:6", cond="Mixb_disease", disdb="MedGen:C1"),
    rec(*C282Y[:2], 7, *C282Y[2:], gene="HFE:3077|HFE-AS1:108783645",
        sig="Pathogenic/Pathogenic,_low_penetrance|risk_factor", af=0.032, rs="1800562",
        **_dz("0021001", "Hereditary_hemochromatosis")),
    rec(1, 6000, 8, "G", "A", gene="RECD:8", stars=1, **_dz("0000104")),
    rec(13, 32900000, 9, "C", "T", gene="BRCA2:675",
        **_dz("0700269", "Hereditary_breast_ovarian_cancer_syndrome")),
    rec(1, 7000, 10, "GTT", "G", gene="RECE:10", mc="SO:0001589|frameshift_variant",
        **_dz("0000105")),
    rec(1, 8000, 11, "A", "G", gene="RECF:11"),
    rec(1, 8100, 12, "A", "T", gene="RECF:11"),
    rec(1, 9000, 13, "G", "A", gene="RECG:13", rs="999"),
    rec(1, 10000, 14, "C", "A", gene="RECH:14", **_dz("0000106")),
    rec(1, 11000, 15, "C", "A", gene="RECI:15", **_dz("0000107")),
    rec(1, 12000, 16, "G", "A", gene="RECJ:16", origin="2"),
    rec(1, 13000, 17, "G", "A", gene="RECK:17", origin="3", **_dz("0000108")),
    rec("MT", 8356, 18, "T", "C", gene="MT-TK:4566", sig="Likely_pathogenic",
        **_dz("0000300", "MERRF_syndrome")),
    rec(1, 14000, 19, "G", "A", gene="RECZ:19", stars=0),
    rec(1, 15000, 20, "G", "A", gene="RECN:20", cond="not_provided",
        disdb="MedGen:CN517202"),
    rec(1, 16000, 21, "G", "A", gene="RECQ:21", **_dz("0000110")),
]
W_GENOME = [
    ("chr1", 1000, None, "G", "A", "0/1"),
    ("chr1", 2000, "rs2", "C", "T", "1/1"),
    ("chr5", 112175000, "rs3", "C", "T", "0/1"),
    ("chr1", 4000, "rs4", "A", "G", "0/1"),
    ("chr1", 5000, "rs5", "G", "T", "0/1"),
    ("chr1", 5500, "rs6", "G", "T", "0/1"),
    ("chr6", 26093141, "rs1800562", "G", "A", "0/1"),
    ("chr1", 6000, "rs8", "G", "A", "0/1"),
    ("chr13", 32900000, "rs9", "C", "T", "0/1"),
    ("chr1", 7000, "rs10", "GTT", "G", "0/1"),
    ("chr1", 8000, "rs11", "A", "T", "0/1"),          # same site, different alt
    ("chr1", 8100, "rs12", "C", "T", "0/1"),          # same site, different ref
    ("chr1", 9001, "rs999", "G", "A", "0/1"),         # rsID equal, position differs
    ("chr1", 10000, "rs14", "C", "A", "0/1", 5, 50),  # low depth
    ("chr1", 11000, "rs15", "C", "A", "0/1", 30, 50),
    ("chr1", 12000, "rs16", "G", "A", "0/1"),         # somatic-only record
    ("chr1", 13000, "rs17", "G", "A", "0/1"),
    ("chrM", 8356, "rs18", "T", "C", "1"),
    ("chr1", 14000, "rs19", "G", "A", "0/1"),         # 0-star record
    ("chr1", 15000, "rs20", "G", "A", "0/1"),
    ("chr1", 16000, "rs21", "G", "A", "./."),         # no-call
]
# The default (gate-open since D29) order. The BRCA2 record is an ACMG AD gene whose
# `any_plp` rule is met, so it is acmg_reportable and sorts in the first group, beside
# APC -- which is the point of the flip: the most actionable finding in the fixture used
# to be a number in `held_back`.
W_ORDER = ["APC", "BRCA2", "DOMA", "MT-TK", "RECB", "HFE", "MIXA", "MIXB", "RECA", "RECE",
           "RECI", "RECK", "RECN", "RECH"]
# The same world as a caller who passes include_sensitive=False sees it.
W_ORDER_GATE_SHUT = [s for s in W_ORDER if s != "BRCA2"]


class _World(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.W = build_world(cls.tmp, W_GENOME, W_RECORDS, W_GENCC, name="main")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, True)

    def setUp(self):
        clinical._ACMG_CACHE = None

    def world(self, genome, records, gencc, name, **kw):
        return build_world(self.tmp, genome, records, gencc, name=name, **kw)


class MainWorldTests(_World):
    def test_default_view_order_and_held_back(self):
        """Why: brief 4 ordering (ACMG reportable, stars, two copies, call quality) puts
        the most actionable, best-supported findings first. **This is the gate-open side:
        the default since D29.** The person who asked for their clinical findings gets
        the BRCA2 finding, not a count of it, so nothing about the sensitive genes is
        held back, counted or mentioned; only the star bar holds anything back (D1).
        min_stars=2 is pinned: the default is the floor (1) since 2026-12-13, and W_ORDER is the
        14 findings at or above two stars."""
        out = call(self.W, min_stars=2, limit=25)
        self.assertIs(out.filters.include_sensitive, True)
        self.assertEqual([f.genes[0].symbol for f in out.findings], W_ORDER)
        self.assertEqual(out.total_matches, 14)
        self.assertEqual(out.held_back.below_min_stars, 1)
        self.assertEqual(out.held_back.sensitive_genes, 0)
        # the floor is the default, so the call that shows what the raised bar held back
        # is the plain default call: it drops min_stars instead of naming it (2026-12-13)
        self.assertEqual(out.held_back.below_min_stars_call, "clinical_variants()")
        self.assertIsNone(out.held_back.sensitive_genes_call)
        self.assertEqual(out.next, ["clinical_variants()"])
        # none of the gate's notes may appear on an ordinary call, and no note or call
        # string may tell the caller to pass a parameter that is already the default
        for note in (clinical.SENSITIVE_NOTE.format(n=1),
                     clinical.SENSITIVE_GENE_QUERY_NOTE):
            self.assertNotIn(note, out.notes)
        self.assertFalse([n for n in out.notes if "second opt-in" in n])
        self.assertFalse([s for s in out.notes + out.next if "include_sensitive" in s])
        self.assertEqual(out.clinvar_release, RELEASE)
        self.assertEqual(out.catalog_built_at, PINNED)
        self.assertEqual(out.acmg.genes_on_list, 84)
        self.assertEqual(out.acmg.reportable_findings, 2)   # APC and BRCA2
        self.assertIsNone(out.sex_check)

    def test_the_default_star_bar_is_the_floor_and_holds_nothing_back(self):
        """Owner decision 2026-12-13: `min_stars` defaults to 1, the lowest review level
        ClinVar assigns, so no record is held back for having a single submitter. RECD is
        this world's one-star finding: on the default call it is shown, nothing is counted
        below the bar, and no note or call string offers a lower one -- there is none to
        offer. 0-star records are a separate matter and stay out at every setting
        (test_zero_star_never_mentioned). This is the test that fails if the bar creeps
        back up."""
        out = call(self.W, limit=25)
        self.assertEqual(out.filters.min_stars, 1)
        self.assertIn("RECD", [f.genes[0].symbol for f in out.findings])
        self.assertEqual(one(out, "RECD").stars, 1)
        self.assertEqual(out.total_matches, len(W_ORDER) + 1)
        self.assertEqual(out.held_back.below_min_stars, 0)
        self.assertIsNone(out.held_back.below_min_stars_call)
        self.assertFalse([s for s in out.notes + out.next if "min_stars" in s])

    def test_the_gate_closed_view_order_and_held_back(self):
        """Why: the other side of D29. `include_sensitive=False` must still do everything
        the old default did -- hide the BRCA2 finding, count it, name the call that shows
        it -- so a client that wants those genes left out of a conversation still can.
        The call it names is now the plain default call, because opening the gate means
        dropping the argument rather than adding one. min_stars=2 is pinned: the default is the floor (1) since 2026-12-13."""
        out = call(self.W, min_stars=2, include_sensitive=False, limit=25)
        self.assertIs(out.filters.include_sensitive, False)
        self.assertEqual([f.genes[0].symbol for f in out.findings], W_ORDER_GATE_SHUT)
        self.assertEqual(out.total_matches, 13)
        self.assertEqual(out.held_back.below_min_stars, 1)
        self.assertEqual(out.held_back.sensitive_genes, 1)
        self.assertEqual(out.held_back.below_min_stars_call,
                         "clinical_variants(include_sensitive=False)")
        self.assertEqual(out.held_back.sensitive_genes_call,
                         "clinical_variants(min_stars=2)")
        self.assertEqual(out.next, ["clinical_variants(include_sensitive=False)",
                                    "clinical_variants(min_stars=2)"])
        self.assertIn(clinical.SENSITIVE_NOTE.format(n=1), out.notes)
        self.assertEqual(out.acmg.reportable_findings, 1)   # APC only; BRCA2 is hidden
        self.assertIsNone(out.sex_check)

    def test_carrier_finding(self):
        """Why: spec test 1. A 2-star het in an AR-only gene is the one case the word
        "carrier" is allowed (D5); the review status is printed in words."""
        f = one(call(self.W), "RECA")
        self.assertEqual(f.interpretation, "carrier")
        self.assertEqual(f.interpretation_text, INTERPRETATION_TEXT["carrier"])
        self.assertEqual(f.stars, 2)
        self.assertEqual(f.review_status, "criteria provided, multiple submitters, no conflicts")
        self.assertEqual(f.review_status_plain, "several labs agree, using published criteria")
        self.assertEqual(f.zygosity, "heterozygous")
        self.assertEqual(f.rsid, "rs1001")          # from the catalog; genome rsid missing
        self.assertEqual(f.clinvar.url, "https://www.ncbi.nlm.nih.gov/clinvar/variation/1/")
        self.assertEqual(f.inheritance[0].source, "gencc_condition")
        # the genome row has no rsID, so query_variant(rsid=...) would miss it (item 8)
        self.assertEqual(f.next, ["query_variant(chrom='chr1', pos=1000)"])
        self.assertFalse(f.genes[0].on_acmg_list)

    def test_homozygote_in_recessive_gene(self):
        """Why: spec test 2. Two copies of a recessive variant is consistent with the
        condition and sorts before single copies."""
        out = call(self.W, limit=25)
        f = one(out, "RECB")
        self.assertEqual(f.interpretation, "consistent_with_affected")
        syms = [x.genes[0].symbol for x in out.findings]
        self.assertLess(syms.index("RECB"), syms.index("RECA"))

    def test_dominant_acmg_gene_first(self):
        """Why: spec test 3. An ACMG-reportable dominant finding is the most actionable
        and must come before a higher-star non-ACMG finding. Since D29 the BRCA2 finding
        is reportable and visible too, so the first group holds both, and the 3-star
        non-ACMG finding still comes after them."""
        out = call(self.W)
        f = out.findings[0]
        self.assertEqual(f.genes[0].symbol, "APC")
        self.assertEqual(f.interpretation, "dominant_variant_present")
        self.assertTrue(f.acmg_reportable)
        self.assertTrue(f.genes[0].acmg_rule_met)
        self.assertEqual(out.findings[1].genes[0].symbol, "BRCA2")
        self.assertTrue(out.findings[1].acmg_reportable)
        self.assertEqual(out.findings[2].genes[0].symbol, "DOMA")
        self.assertEqual(out.findings[2].stars, 3)
        # the gate-closed view is the pre-D29 one: DOMA straight after APC
        shut = call(self.W, include_sensitive=False)
        self.assertEqual([x.genes[0].symbol for x in shut.findings[:2]], ["APC", "DOMA"])

    def test_mixed_gene_never_says_carrier(self):
        """Why: spec test 4 / D5. In a gene with dominant and recessive conditions a
        single copy may matter; calling it a carrier finding would falsely reassure."""
        out = call(self.W)
        for sym in ("MIXA", "MIXB"):
            f = one(out, sym)
            self.assertEqual(f.interpretation, "single_variant_recessive_or_dominant_unclear")
            self.assertEqual(f.interpretation_text,
                             INTERPRETATION_TEXT["single_variant_recessive_or_dominant_unclear"])
            texts = [f.interpretation_text, *f.caveat_text,
                     *[x.acmg_rule_note or "" for x in f.genes]]
            self.assertFalse(any("carrier" in t.lower() for t in texts), sym)

    def test_hfe_c282y_het_rule_not_met(self):
        """Why: spec test 5. ACMG reports HFE only for C282Y homozygotes; the record's
        CLNSIG with low-penetrance and risk_factor terms must still be kept (D2)."""
        f = one(call(self.W), "HFE")
        self.assertEqual(f.interpretation, "risk_allele_low_penetrance")
        hfe = next(x for x in f.genes if x.symbol == "HFE")
        self.assertIs(hfe.acmg_rule_met, False)
        self.assertEqual(hfe.acmg_rule_note, RULE_NOTES["specific_variant_homozygous"])
        self.assertIn("acmg_rule_note", f.caveats)
        self.assertEqual(f.significance, "Pathogenic")
        self.assertTrue(f.low_penetrance)
        self.assertEqual(f.other_terms, ["risk_factor"])
        self.assertIn("low_penetrance", f.caveats)
        self.assertIn("common_variant", f.caveats)      # AF_EXAC 0.032 (D11)
        self.assertFalse(f.acmg_reportable)
        self.assertEqual([x.symbol for x in f.genes], ["HFE", "HFE-AS1"])

    def test_one_star_held_back_and_counted_once(self):
        """Why: spec test 7 / D1. Single-submitter claims are shown on request only, and
        the person is told how many there are and how to see them."""
        out = call(self.W)
        self.assertFalse(by_gene(out, "RECD"))
        out1 = call(self.W, min_stars=1, limit=25)
        f = one(out1, "RECD")
        self.assertIn("single_submitter", f.caveats)
        self.assertEqual(f.review_status_plain, REVIEW_STATUS_PLAIN_1)
        self.assertEqual(out1.held_back.below_min_stars, 0)
        self.assertEqual(out1.total_matches, 15)

    def test_sensitive_gene_hidden_only_when_the_caller_closes_the_gate(self):
        """Why: spec test 8 / D7 as amended by D29. **Gate closed side, set explicitly.**
        BRCA2 results are withheld only for a caller who asked for that; then the hidden
        count is given and no sensitive gene symbol may appear anywhere in the response.
        The second half pins the open side, which is the default: the finding itself
        comes back."""
        out = call(self.W, include_sensitive=False, limit=25)
        self.assertEqual(out.held_back.sensitive_genes, 1)
        self.assertIsNone(_SENS_RE.search(out.model_dump_json()))
        self.assertTrue(any("second opt-in" in n for n in out.notes))
        self.assertFalse(by_gene(out, "BRCA2"))
        for shown in (call(self.W, limit=25),                       # the default
                      call(self.W, include_sensitive=True, limit=25)):
            # BRCA2 is an ACMG AD gene: the bundled inheritance decides (D4)
            self.assertEqual(one(shown, "BRCA2").interpretation,
                             "dominant_variant_present")
            self.assertTrue(one(shown, "BRCA2").acmg_reportable)
            self.assertEqual(shown.held_back.sensitive_genes, 0)
            self.assertTrue(_SENS_RE.search(shown.model_dump_json()))

    def test_matching_is_by_position_and_alleles(self):
        """Why: spec test 9. ClinVar is joined on (chrom, pos, ref, alt), never by rsID
        or position alone; an indel must match and a different allele must not."""
        out = call(self.W, limit=25)
        f = one(out, "RECE")
        self.assertEqual((f.ref, f.alt), ("GTT", "G"))
        self.assertFalse(by_gene(out, "RECF"))
        self.assertFalse(by_gene(out, "RECG"))

    def test_low_confidence_call_shown_flagged_and_after(self):
        """Why: spec test 10. A weakly supported pathogenic call is shown (never
        silently dropped) but flagged and ranked after an equal good call."""
        out = call(self.W, limit=25)
        f = one(out, "RECH")
        self.assertTrue(f.call.low_confidence)
        self.assertEqual(f.call.dp, 5)
        self.assertIn("low_confidence_call", f.caveats)
        syms = [x.genes[0].symbol for x in out.findings]
        self.assertLess(syms.index("RECI"), syms.index("RECH"))

    def test_somatic_only_never_reported(self):
        """Why: spec test 11 / D9. Somatic-only (tumour) classifications say nothing
        about inherited risk; germline+somatic records stay."""
        out = call(self.W, min_stars=1, include_sensitive=True, limit=25)
        self.assertFalse(by_gene(out, "RECJ"))
        self.assertTrue(by_gene(out, "RECK"))
        self.assertEqual(catalog_rows(self.W["clinvar"],
                                      "SELECT count(*) FROM variants WHERE variation_id=16"),
                         [(0,)])

    def test_chrM_record(self):
        """Why: spec test 13. ClinVar's `MT` contig must match the genome's chrM, and
        heteroplasmy is something these data cannot measure."""
        f = one(call(self.W), "MT-TK")
        self.assertEqual(f.chrom, "chrM")
        self.assertEqual(f.interpretation, "mitochondrial_variant")
        self.assertIn("heteroplasmy", f.caveats)
        self.assertEqual(f.zygosity, "haploid")

    def test_zero_star_never_mentioned(self):
        """Why: D1/D15. 0-star records have no assertion criteria; they are never shown
        and never counted, at any setting."""
        for kw in ({}, {"min_stars": 1}, {"min_stars": 1, "include_sensitive": False},
                   {"gene": "RECZ"}, {"gene": "RECZ", "include_sensitive": False}):
            out = call(self.W, limit=25, **kw)
            text = out.model_dump_json()
            self.assertNotIn("RECZ", json.dumps([f.model_dump() for f in out.findings]))
            self.assertNotIn("clinvar:19", text)
            self.assertNotIn("variation/19/", text)
        out = call(self.W, gene="RECZ")
        self.assertEqual((out.total_matches, out.held_back.below_min_stars,
                          out.held_back.sensitive_genes), (0, 0, 0))
        # with the gate open (the default) the zero-findings note has no "outside the
        # genes that carry a second opt-in" clause to add: nothing was left out
        self.assertIn("no matching P/LP ClinVar variants at >= 1 stars", out.notes)
        shut = call(self.W, gene="RECZ", include_sensitive=False)
        self.assertIn("no matching P/LP ClinVar variants at >= 1 stars outside the genes "
                      "that carry a second opt-in", shut.notes)

    def test_condition_not_specified(self):
        """Why: the spec requires the tool, not the builder, to make ClinVar's
        `not_provided` placeholder readable and to flag it."""
        out = call(self.W, limit=25)
        f = one(out, "RECN")
        self.assertEqual(f.conditions[0].name, "condition not specified")
        self.assertIn("condition_not_specified", f.caveats)
        g_ = one(out, "RECA")
        self.assertEqual(g_.conditions[0].name, "Reca disease")
        self.assertNotIn("condition_not_specified", g_.caveats)

    def test_fixed_texts_on_every_success_path(self):
        """Why: spec test 18. The statement, the cannot-see list, the
        release and the citation must travel with every answer, even an empty one."""
        for kw in ({}, {"gene": "NOPE"}, {"gene": "RECD"}, {"gene": "BRCA2"},
                   {"gene": "BRCA2", "include_sensitive": False},   # D14's fixed answer
                   {"acmg_only": True}, {"acmg_only": True, "include_sensitive": False},
                   {"min_stars": 4}):
            out = call(self.W, **kw)
            self.assertEqual(out.statement, _LIT_STATEMENT.format(date=RELEASE), kw)
            self.assertEqual(out.cannot_see, _LIT_CANNOT_SEE, kw)
            self.assertEqual(len(out.cannot_see), 5)
            self.assertEqual(out.clinvar_release, RELEASE)
            self.assertIn(clinical.SOURCE_NOTE.format(date=RELEASE, gencc="2026-11-30"),
                          out.notes, kw)
            self.assertIn(clinical.NON_WGS_NOTE, out.notes)

    def test_zero_findings_with_held_back_never_reads_as_none(self):
        """Why: spec test 19. "Nothing found" when findings sit behind a gate would be a
        false all-clear. min_stars=2 is pinned: the default is the floor (1) since 2026-12-13: RECD is a one-star finding, so at the
        default it is shown rather than held back and there is no gate to test."""
        out = call(self.W, gene="RECD", min_stars=2)
        self.assertEqual(out.total_matches, 0)
        self.assertEqual(out.held_back.below_min_stars, 1)
        text = " ".join(out.notes).lower()
        self.assertNotIn("no matching", text)
        self.assertNotIn("none", text)
        self.assertIn("this is not a negative result", text)
        self.assertEqual(out.next, ["clinical_variants(gene='RECD')"])

    def test_paging_has_no_overlap_or_gap(self):
        """Why: spec test 16/26. Following the paging `next` call must give every finding
        exactly once, in the same order."""
        full = [f.id for f in call(self.W, limit=25).findings]
        seen, kw = [], {"limit": 4}
        while True:
            out = call(self.W, **kw)
            seen += [f.id for f in out.findings]
            pages = [n for n in out.next if "offset=" in n]
            if not pages:
                break
            self.assertIn(pages[0], out.more_results)
            kw = next_args(out)
            self.assertEqual((kw["limit"], kw["offset"]), (4, len(seen)))
        self.assertEqual(seen, full)
        out = call(self.W)
        self.assertIn("clinical_variants(offset=10, continuation=", out.next[-1])

    def test_invalid_parameters_raise(self):
        """Why: out-of-range values must be refused with the valid range named, not
        clamped silently (0 stars is never offered, D1)."""
        for kw, needle in (({"min_stars": 0}, "1-4"), ({"min_stars": 5}, "1-4"),
                           ({"limit": 0}, "1-25"), ({"limit": 26}, "1-25"),
                           ({"offset": -1}, "offset")):
            out = call(self.W, **kw)
            self.assertIsInstance(out, ErrorOut, kw)
            self.assertIn(needle, out.message)

    def test_acmg_only_and_d16(self):
        """Why: D16, acmg_only keeps ACMG-list findings whose rule is not met (labelled),
        with rule-met findings first. **Gate open (the default):** BRCA1/2 are ACMG genes,
        so the BRCA2 finding is simply one of the ACMG findings now, and the D18
        filtered-query sentence -- which exists to avoid reporting a count that could only
        mean BRCA -- has nothing to say."""
        out = call(self.W, acmg_only=True)
        self.assertEqual([f.genes[0].symbol for f in out.findings],
                         ["APC", "BRCA2", "HFE"])
        self.assertIs(out.findings[2].genes[0].acmg_rule_met, False)   # HFE C282Y het
        self.assertEqual(out.held_back.sensitive_genes, 0)
        self.assertIsNone(out.held_back.sensitive_genes_call)
        self.assertEqual(out.next, [])
        self.assertFalse([n for n in out.notes if n.startswith(D18_SENTENCE[:40])])

    def test_acmg_only_with_the_gate_closed_gives_the_fixed_sentence(self):
        """Why: D18, which survives D29 for the caller who closes the gate. The only
        sensitive ACMG genes are BRCA1/2, so a hidden count under acmg_only would say
        "you have a BRCA finding"; it is not given, only the fixed sentence, and the call
        that sentence names is now the plain default call."""
        out = call(self.W, acmg_only=True, include_sensitive=False)
        self.assertEqual([f.genes[0].symbol for f in out.findings], ["APC", "HFE"])
        self.assertIs(out.findings[1].genes[0].acmg_rule_met, False)
        self.assertEqual(out.held_back.sensitive_genes, 0)
        self.assertIsNone(out.held_back.sensitive_genes_call)
        self.assertEqual(out.next, [])
        self.assertIn(D18_SENTENCE.format(call="clinical_variants(acmg_only=True)"),
                      out.notes)

    def test_gene_filter(self):
        """Why: `gene` is matched case-insensitively and trimmed; an unknown symbol is a
        clear note, not an error; a blank one means no filter."""
        self.assertEqual([f.genes[0].symbol for f in call(self.W, gene="  hfe ").findings],
                         ["HFE"])
        out = call(self.W, gene="NOPE")
        self.assertEqual(out.findings, [])
        self.assertIn("no ClinVar P/LP records for gene NOPE in this catalog", out.notes)
        self.assertEqual(call(self.W, gene="   ", min_stars=2).total_matches, 14)
        self.assertIsNone(call(self.W, gene="   ").filters.gene)

    def test_lower_case_gene_through_the_pipeline(self):
        """Why: `gene='hfe'` must still find HFE, while the call strings keep the
        caller's own spelling."""
        out = call(self.W, gene="hfe", min_stars=3)
        self.assertEqual(out.held_back.below_min_stars, 1)
        self.assertEqual(out.next, ["clinical_variants(gene='hfe')"])
        self.assertEqual(out.filters.gene, "hfe")

    def test_no_call_note_is_global(self):
        """Why: the no-call count is computed before `gene` narrowing, so it reports the
        same number whatever gene is asked about."""
        for kw in ({}, {"gene": "HFE"}):
            out = call(self.W, **kw)
            self.assertIn("1 catalog sites had a no-call genotype and were not assessed",
                          out.notes, kw)

    def test_response_cap_sheds_and_stays_within_budget(self):
        """Why: the response-size cap must shed trailing findings (marked, never silent)
        and the final payload must fit the budget; the fixed texts are never shed."""
        full = call(self.W, limit=25)
        size = len(full.model_dump_json())
        n = size - 4000
        with budget(n):
            out = call(self.W, limit=25)
        self.assertIsInstance(out, clinical.ClinicalVariantsOut)
        self.assertTrue(out.truncated)
        self.assertLess(out.returned, 14)
        self.assertEqual(out.returned, len(out.findings))
        self.assertLessEqual(len(out.model_dump_json()), n)
        self.assertEqual(out.cannot_see, list(CANNOT_SEE))
        self.assertEqual(out.held_back.sensitive_genes, 0)   # gate open: nothing hidden
        self.assertIn(f"offset={out.returned}", out.truncation)
        # a page that carries a paging hook: the hook is corrected to the first shed
        # finding (no gap) and the final payload still fits
        paged = call(self.W)
        self.assertIn("clinical_variants(offset=10, continuation=", paged.next[-1])
        n2 = len(paged.model_dump_json()) - 3000
        with budget(n2):
            out = call(self.W)
        self.assertTrue(out.truncated)
        self.assertLess(out.returned, 10)
        self.assertLessEqual(len(out.model_dump_json()), n2)
        self.assertIn(f"clinical_variants(offset={out.returned}, continuation=", out.next[-1])
        rest = call(self.W, **next_args(out))
        self.assertEqual([f.id for f in out.findings + rest.findings],
                         [f.id for f in full.findings])
        with budget(3000):
            err = call(self.W, limit=25)
        self.assertIsInstance(err, ErrorOut)
        self.assertEqual(err.error_type, "response_too_large")
        # the oversize path with the gate CLOSED is the one that must leak nothing: a
        # symbol or an include_sensitive=True hint in the error would say the hidden
        # finding exists (the open call above has nothing to hide)
        with budget(3000):
            shut = call(self.W, limit=25, include_sensitive=False)
        self.assertEqual(shut.error_type, "response_too_large")
        text = shut.model_dump_json()
        self.assertIsNone(_SENS_RE.search(text))
        self.assertNotIn("include_sensitive=True", text)

    def test_tool_is_registered_with_a_valid_description(self):
        """Why: spec test 20. The description is what clients see; test_steering_text
        enforces the shared rules for every tool."""
        tools = {t.name: t for t in run(mcp.list_tools())}
        d = tools["clinical_variants"].description
        self.assertTrue(" ".join(d.split()).startswith("Use when"))
        self.assertLessEqual(len(" ".join(d.split())), 2000)
        self.assertEqual(set(tools["clinical_variants"].inputSchema["properties"]),
                         {"min_stars", "gene", "acmg_only", "include_sensitive",
                          "show_withheld_condition_names", "limit", "offset", "continuation"})

    def test_structured_errors_through_call_tool(self):
        """Why: FastMCP validates the result against the return annotation; without
        `| ErrorOut` every structured error would become an opaque ToolError and the
        model would never see the message."""
        with use(self.W):
            content, structured = run(mcp.call_tool("clinical_variants", {"min_stars": 0}))
            self.assertTrue(structured["result"]["error"])
            self.assertIn("1-4", structured["result"]["message"])
            content, structured = run(mcp.call_tool("clinical_variants", {}))
            self.assertEqual(structured["result"]["clinvar_release"], RELEASE)
        with use(dict(self.W, clinvar=os.path.join(self.tmp, "missing.db"))):
            _, structured = run(mcp.call_tool("clinical_variants", {}))
        self.assertEqual(structured["result"]["error_type"], "not_found")
        self.assertIn("build_clinvar.py", structured["result"]["suggestion"])


REVIEW_STATUS_PLAIN_1 = "a single submitter, using published criteria"
D18_SENTENCE = ("Findings in genes that carry a second opt-in are neither shown nor counted "
                "in a filtered query; {call} shows them.")
# D26 as amended by D28: the phrase names the narrow opt-in, never the wide gate.
D26_PHRASE = ("condition name withheld: it names a gene that carries a second opt-in; "
              "show_withheld_condition_names=True shows the name")
D21_NOTE = ("The ClinVar condition for this variant is recessive, while the ACMG entry for "
            "this gene is for a dominant condition, so ACMG reportability is not determined "
            "here.")
D22_NOTE = ("Molecular consequence not recorded in ClinVar: whether this variant is "
            "truncating (the only kind ACMG SF reports for this gene) cannot be told.")


class CatalogErrorTests(_World):
    def test_missing_unreadable_and_unknown_catalog(self):
        """Why: spec test 14. A missing or broken catalog must give a clear structured
        error with the build command, never an empty answer that reads as "no
        findings"."""
        out = call(dict(self.W, clinvar=os.path.join(self.tmp, "nope.db")))
        self.assertIsInstance(out, ErrorOut)
        self.assertEqual(out.error_type, "not_found")
        self.assertEqual(out.message, "the ClinVar catalog is not available on this server")
        self.assertIn("python build_clinvar.py --download --download-gencc", out.suggestion)
        junk = os.path.join(self.tmp, "junk.db")
        with open(junk, "wb") as fh:
            fh.write(b"this is not sqlite" * 100)
        nometa = os.path.join(self.tmp, "nometa.db")
        shutil.copy(self.W["clinvar"], nometa)
        with closing(sqlite3.connect(nometa)) as c:
            c.execute("DELETE FROM meta WHERE key='clinvar_release'")
            c.commit()
        for bad in (junk, nometa):
            out = call(dict(self.W, clinvar=bad))
            self.assertIsInstance(out, ErrorOut, bad)
            self.assertEqual(out.error_type, "error")
            self.assertEqual(out.message,
                             "the ClinVar catalog is unreadable or from an unknown build")
        out = call(dict(self.W, genome=os.path.join(self.tmp, "nogenome.db")))
        self.assertEqual((out.error_type, out.entity), ("not_found", "genome"))

    def test_join_uses_the_genome_index_and_the_attach_is_read_only(self):
        """Why: the production genome has 4.87M rows; the join must probe its
        (chrom, pos) index, never scan it, and the catalog must not be writable."""
        with use(self.W):
            with closing(config.connect_ro("genome")) as gn:
                gn.execute("ATTACH DATABASE ? AS c", (f"file:{self.W['clinvar']}?mode=ro",))
                plan = [r[3] for r in gn.execute("EXPLAIN QUERY PLAN " +
                                                 clinical._JOIN_SQL)]
                self.assertTrue(any("SEARCH gv USING INDEX idx_variants_pos" in p
                                    for p in plan), plan)
                self.assertFalse(any(p.startswith("SCAN gv") for p in plan), plan)
                with self.assertRaises(sqlite3.OperationalError):
                    gn.execute("DELETE FROM c.variants")


class AcmgDegradedTests(_World):
    def test_non_string_closed_set_entries_degrade_without_hiding_findings(self):
        """Arrays and objects are valid JSON but cannot be inheritance or rule tokens."""
        bad = os.path.join(self.tmp, "invalid_rule.json")
        for field in ("inheritance", "rule"):
            for value in ([], {}):
                with self.subTest(field=field, value=value):
                    gene = dict(gene="APC", phenotype="p", added="1.0",
                                inheritance="AD", rule="any_plp")
                    gene[field] = value
                    with open(bad, "w") as fh:
                        json.dump(dict(version="3.3", citation={"text": "x"}, genes=[gene]), fh)
                    with mock.patch.object(clinical, "_ACMG_CACHE", None), \
                            mock.patch.object(clinical, "ACMG_PATH", bad), \
                            self.assertLogs("genoscope.acmg", "ERROR") as logged:
                        out = call(self.W, gene="APC")
                        error = call(self.W, acmg_only=True)
                    self.assertIn(f"APC: {field}", logged.output[0])
                    self.assertIsNone(out.acmg)
                    self.assertIsNone(one(out, "APC").genes[0].on_acmg_list)
                    self.assertIn(clinical.ACMG_DEGRADED_NOTE, out.notes)
                    self.assertIsInstance(error, ErrorOut)
                    self.assertEqual(error.entity, "acmg")

    def test_tool_degrades_when_the_acmg_list_cannot_load(self):
        """Why: a broken bundled file must not hide findings; ACMG fields go null, a note
        says why, and acmg_only (which needs the list) is refused."""
        bad = os.path.join(self.tmp, "bad_acmg.json")
        with open(bad, "w") as fh:
            fh.write("{oops")
        for path in (bad, bad + ".missing"):
            clinical._ACMG_CACHE = None
            with mock.patch.object(clinical, "ACMG_PATH", path), \
                    self.assertLogs("genoscope.acmg", "ERROR"):
                out = call(self.W, min_stars=2, limit=25)
                err = call(self.W, acmg_only=True)
            self.assertEqual(out.total_matches, 14)
            self.assertIsNone(out.acmg)
            self.assertIn("the ACMG list could not be loaded; ACMG status is not shown",
                          out.notes)
            for f in out.findings:
                self.assertFalse(f.acmg_reportable)
                for x in f.genes:
                    self.assertEqual((x.on_acmg_list, x.acmg_inheritance, x.acmg_rule,
                                      x.acmg_rule_met, x.acmg_rule_note),
                                     (None, None, None, None, None))
            self.assertEqual(one(out, "APC").interpretation, "dominant_variant_present")
            self.assertIsInstance(err, ErrorOut)
            self.assertEqual(err.error_type, "error")
        clinical._ACMG_CACHE = None


class SmallWorldTests(_World):
    def test_sparse_catalog_preserves_unknowns_through_registered_tool(self):
        """Missing optional values must survive the builder and registered response."""
        record = rec(1, 100, 11, "G", "A", gene="TTN", cond=None, disdb=None,
                     mc=None, origin=None, af=".") + ";AF_TGP=bad;AF_ESP;RS"
        w = self.world([("chr1", 100, None, "G", "A", "0/1", None, None, None)],
                       [record], [], "sparse")
        with closing(sqlite3.connect(w["clinvar"])) as db, db:
            db.execute("UPDATE variants SET allele_id=NULL")
            db.execute("DELETE FROM meta WHERE key='built_at'")
        with use(w):
            result = run(mcp.call_tool("clinical_variants", {}))[1]["result"]
        self.assertIsNone(result["catalog_built_at"])
        self.assertIsNone(result["gencc_run_date"])
        f, = result["findings"]
        self.assertIsNone(f["clinvar"]["allele_id"])
        self.assertIsNone(f["rsid"])
        self.assertIsNone(f["genes"][0]["gene_id"])
        self.assertIsNone(f["genes"][0]["acmg_rule_met"])
        self.assertEqual(f["call"], dict(dp=None, gq=None, filter=None, low_confidence=False))
        self.assertEqual(f["conditions"], [])
        self.assertEqual(f["other_terms"], [])
        self.assertEqual(f["molecular_consequence"], [])
        self.assertEqual(f["caveats"], ["condition_not_specified", "acmg_rule_note"])
        self.assertEqual(f["next"], ["query_variant(chrom='chr1', pos=100)"])

    def test_merged_evidence_is_stable_across_catalog_and_call_order(self):
        """A withheld condition still informs inheritance. A hidden conflict cannot
        contribute a note or partner, even when one merged record names a visible gene."""
        records = [rec(1, 100, 12, "G", "A", gene="OTHER:2", cond="Other"),
                   rec(1, 100, 11, "G", "A", gene="MYH11:1", cond="BRCA1-related"),
                   rec(1, 200, 21, "G", "A", gene="MYH11:1"),
                   rec(1, 200, 22, "G", "A", gene="BRCA1:3"),
                   rec(1, 300, 31, "G", "A", gene="MYH11:1", stars=3)]
        rows = [("chr1", pos, None, "G", "A", "0/1") for pos in (100, 200, 300)]
        rows.append(("chr1", 200, None, "G", "A", "1/1", None, 50))
        outputs = []
        for i, (calls, catalog) in enumerate(((rows, records), (rows[::-1], records[::-1]))):
            w = self.world(calls, catalog, [g("MYH11")], f"merged_{i}")
            out = call(w, include_sensitive=False, gene="myh11")
            outputs.append(out.model_dump_json())
            self.assertEqual([f.id for f in out.findings], ["clinvar:31", "clinvar:11"])
            f = out.findings[1]
            self.assertEqual(f.clinvar.also_variation_ids, [12])
            self.assertEqual([gene.symbol for gene in f.genes], ["MYH11", "OTHER"])
            self.assertEqual(f.same_gene_partners, [31])
            self.assertIsNone(f.genes[0].acmg_rule_met)
            self.assertEqual(f.genes[0].acmg_rule_note, D21_NOTE)
            self.assertIsNone(f.conditions[0].mondo)
            self.assertIsNone(f.conditions[0].medgen)
            self.assertNotIn("BRCA1", outputs[-1])
            self.assertNotIn("Conflicting calls", outputs[-1])
            self.assertIn("Conflicting calls at 1", " ".join(call(w).notes))
        self.assertEqual(*outputs)

    def test_hfe_homozygotes(self):
        """Why: spec test 5. A C282Y homozygote meets the ACMG HFE rule; another HFE
        variant in two copies does not."""
        recs = [rec(*C282Y[:2], 1, *C282Y[2:], gene="HFE:3077",
                    sig="Pathogenic/Pathogenic,_low_penetrance|risk_factor",
                    **_dz("0021001")),
                rec(6, 26091179, 2, "C", "G", gene="HFE:3077", **_dz("0021001"))]
        w = self.world([("chr6", 26093141, None, "G", "A", "1/1"),
                        ("chr6", 26091179, None, "C", "G", "1/1")], recs,
                       [_ar("HFE", "MONDO:0021001")], "hfehom")
        out = call(w)
        c282y = next(f for f in out.findings if f.pos == 26093141)
        other = next(f for f in out.findings if f.pos == 26091179)
        self.assertIs(c282y.genes[0].acmg_rule_met, True)
        self.assertTrue(c282y.acmg_reportable)
        self.assertIs(other.genes[0].acmg_rule_met, False)
        self.assertEqual(other.interpretation, "consistent_with_affected")
        self.assertEqual(out.findings[0].pos, 26093141)

    def test_two_variants_partners_and_acmg_two_variant_rule(self):
        """Why: spec test 6 / D5. Two different P/LP variants in one recessive gene
        cannot be phased from short reads; they must not be read as two separate carrier
        findings, and they meet the ACMG two-variant rule."""
        recs = [rec(2, 1000, 1, "G", "A", gene="RECC:1", **_dz("0000103")),
                rec(2, 1100, 2, "G", "A", gene="RECC:1", **_dz("0000103")),
                rec(1, 45797228, 3, "C", "T", gene="MUTYH:4595", **_dz("0012041")),
                rec(1, 45798000, 4, "G", "A", gene="MUTYH:4595", **_dz("0012041")),
                rec(2, 2000, 5, "G", "A", gene="RECL:5", **_dz("0000104")),
                rec(2, 2100, 6, "G", "A", gene="RECL:5", stars=1, **_dz("0000104"))]
        genome = [("chr2", 1000, None, "G", "A", "0/1"), ("chr2", 1100, None, "G", "A", "0/1"),
                  ("chr1", 45797228, None, "C", "T", "0/1"),
                  ("chr1", 45798000, None, "G", "A", "0/1"),
                  ("chr2", 2000, None, "G", "A", "0/1"),
                  ("chr2", 2100, None, "G", "A", "0/1", 5, 50)]
        gencc = [_ar("RECC", "MONDO:0000103"), _ar("MUTYH", "MONDO:0012041"),
                 _ar("RECL", "MONDO:0000104")]
        # min_stars=2 is pinned: RECL's partner has one star, and
        # "partner_below_min_stars" is only reachable above the floor (default 1 since
        # 2026-12-13).
        out = call(self.world(genome, recs, gencc, "two"), min_stars=2, limit=25)
        recc = by_gene(out, "RECC")
        self.assertEqual([f.interpretation for f in recc], ["two_variants_phase_unknown"] * 2)
        self.assertEqual(recc[0].same_gene_partners, [recc[1].clinvar.variation_id])
        self.assertEqual(recc[1].same_gene_partners, [recc[0].clinvar.variation_id])
        mutyh = by_gene(out, "MUTYH")
        self.assertTrue(all(f.genes[0].acmg_rule_met is True for f in mutyh))
        self.assertTrue(all(f.acmg_reportable for f in mutyh))
        self.assertEqual([f.genes[0].symbol for f in out.findings[:2]], ["MUTYH", "MUTYH"])
        recl = one(out, "RECL")
        self.assertEqual(recl.interpretation, "two_variants_phase_unknown")
        self.assertEqual(recl.same_gene_partners, [6])
        self.assertIn("partner_below_min_stars", recl.caveats)
        self.assertIn("partner_call_low_confidence", recl.caveats)
        single = self.world([("chr1", 45797228, None, "C", "T", "0/1")], recs[2:3],
                            gencc, "mutyh1")
        f = one(call(single), "MUTYH")
        self.assertIs(f.genes[0].acmg_rule_met, False)
        self.assertEqual(f.interpretation, "carrier")       # spec test 22, AR-only GenCC
        self.assertIn(RULE_NOTES["two_plp_variants"], f.caveat_text)

    def test_acmg_recessive_gene_with_dominant_gencc_row(self):
        """Why: spec test 22 / D5. A dominant GenCC condition in an ACMG recessive gene
        blocks the carrier wording."""
        w = self.world([("chr1", 45797228, None, "C", "T", "0/1")],
                       [rec(1, 45797228, 3, "C", "T", gene="MUTYH:4595", **_dz("0012041"))],
                       [_ar("MUTYH", "MONDO:0012041"),
                        g("MUTYH", "Autosomal dominant", "MONDO:0000999", "Moderate")],
                       "mutyhad")
        f = one(call(w), "MUTYH")
        self.assertEqual(f.interpretation, "single_variant_recessive_or_dominant_unclear")

    def test_acmg_dominant_override(self):
        """Why: spec test 27 / D4. For an ACMG gene the bundled inheritance decides when
        the variant's own condition is (also) dominant; a disease-level AR GenCC row is
        listed but must not turn a reportable dominant finding into the mixed reading."""
        w = self.world([("chr3", 37050000, None, "G", "A", "0/1")],
                       [rec(3, 37050000, 1, "G", "A", gene="MLH1:4292",
                            cond="Lynch_syndrome|Mismatch_repair_deficiency",
                            disdb="MONDO:MONDO:0000401|MONDO:MONDO:0000402")],
                       [g("MLH1", "Autosomal dominant", "MONDO:0000401"),
                        _ar("MLH1", "MONDO:0000402")], "mlh1")
        f = one(call(w), "MLH1")
        self.assertEqual(f.interpretation, "dominant_variant_present")
        self.assertTrue(f.acmg_reportable)
        srcs = {(e.source, tuple(e.modes)) for e in f.inheritance}
        self.assertIn(("gencc_condition", ("AR",)), srcs)
        self.assertIn(("acmg", ("AD",)), srcs)

    def test_recessive_condition_in_acmg_dominant_gene(self):
        """Why: D21. ClinVar records such as MYH11 VCV 1252066 and RYR1 VCV 1030857 are
        P/LP for a recessive condition in a gene ACMG lists for a dominant one; saying
        "one copy is enough" and calling it reportable would be false."""
        recs = [rec(16, 15800000, 1252066, "G", "A", gene="MYH11:4629",
                    **_dz("0000601", "Megacystis-microcolon-intestinal_hypoperistalsis")),
                rec(19, 38990000, 1030857, "G", "A", gene="RYR1:6261",
                    **_dz("0000602", "King_Denborough_syndrome_recessive"))]
        gencc = [g("MYH11", "Autosomal dominant", "MONDO:0000600"),
                 _ar("MYH11", "MONDO:0000601"),
                 g("RYR1", "Autosomal dominant", "MONDO:0000603"),
                 _ar("RYR1", "MONDO:0000602")]
        w = self.world([("chr16", 15800000, None, "G", "A", "0/1"),
                        ("chr19", 38990000, None, "G", "A", "0/1"),
                        ("chr5", 112175000, None, "C", "T", "0/1")],
                       recs + [rec(5, 112175000, 3, "C", "T", gene="APC:324", stars=1)],
                       gencc, "d21")
        out = call(w, min_stars=1)
        for sym in ("MYH11", "RYR1"):
            f = one(out, sym)
            self.assertEqual(f.interpretation,
                             "single_variant_recessive_or_dominant_unclear", sym)
            self.assertIsNone(f.genes[0].acmg_rule_met, sym)
            self.assertEqual(f.genes[0].acmg_rule_note, D21_NOTE)
            self.assertIn(D21_NOTE, f.caveat_text)
            self.assertFalse(f.acmg_reportable)
        self.assertEqual(out.findings[0].genes[0].symbol, "APC")   # 1-star but reportable
        self.assertEqual(out.acmg.reportable_findings, 1)

    def test_duplicate_location_records_merge(self):
        """Why: spec test 23. ClinVar files one allele under several ids; one allele
        must not become its own partner (a false two-variant reading)."""
        recs = [rec(17, 78078000, 3001, "G", "A", gene="GAA:2548", **_dz("0009290")),
                rec(17, 78078000, 3002, "G", "A", gene="GAA:2548", stars=1,
                    **_dz("0009290"))]
        w = self.world([("chr17", 78078000, None, "G", "A", "0/1")], recs,
                       [_ar("GAA", "MONDO:0009290")], "dup")
        out = call(w, min_stars=1)
        self.assertEqual(len(out.findings), 1)
        f = out.findings[0]
        self.assertEqual(f.id, "clinvar:3001")
        self.assertEqual(f.clinvar.also_variation_ids, [3002])
        self.assertEqual(f.same_gene_partners, [])
        self.assertNotEqual(f.interpretation, "two_variants_phase_unknown")
        self.assertIs(f.genes[0].acmg_rule_met, False)
        self.assertEqual(call(w).total_matches, 1)    # merged finding takes 2 stars

    def test_genotype_edge_cases_and_ordering_totality(self):
        """Why: spec tests 24 and 28. Odd genotypes must give honest zygosity (never a
        carrier reading from a half call), a no-call row must not hide a real call, and
        ordering must be total (half calls with heterozygotes, no-gene records first)."""
        recs = [rec(2, 4000, 1, "G", "A", gene="RECR:1", **_dz("0000201")),
                rec(2, 5000, 2, "G", "A", gene="RECS:2", **_dz("0000202")),
                rec(2, 6000, 3, "G", "A", gene="RECT:3", **_dz("0000203")),
                rec(2, 7000, 4, "G", "A", gene="RECU:4", **_dz("0000204")),
                rec(2, 8000, 5, "G", "A", gene=None, **_dz("0000205"))]
        genome = [("chr2", 4000, None, "G", "A", "1/2"),
                  ("chr2", 5000, None, "G", "A", "./1"),
                  ("chr2", 6000, None, "G", "A", "0/2"),
                  ("chr2", 7000, None, "G", "A", "./."),
                  ("chr2", 7000, None, "G", "A", "0/1"),
                  ("chr2", 8000, None, "G", "A", "0/1")]
        gencc = [_ar(s, f"MONDO:000020{i}") for i, s in
                 enumerate(("RECR", "RECS", "RECT", "RECU"), 1)]
        out = call(self.world(genome, recs, gencc, "gt"))
        f = one(out, "RECR")
        self.assertEqual(f.zygosity, "heterozygous")
        self.assertIn("multi_allelic_gt", f.caveats)
        f = one(out, "RECS")
        self.assertEqual(f.zygosity, "half_call")
        self.assertIn("half_call", f.caveats)
        self.assertNotEqual(f.interpretation, "carrier")
        self.assertFalse(by_gene(out, "RECT"))
        self.assertEqual(one(out, "RECU").zygosity, "heterozygous")
        self.assertEqual(out.findings[0].genes, [])
        self.assertEqual(out.findings[0].interpretation, "inheritance_not_determined")
        self.assertEqual([f.genes[0].symbol for f in out.findings[1:]],
                         ["RECR", "RECS", "RECU"])     # half_call sorts with het
        self.assertFalse(any("no-call" in n for n in out.notes))

    def test_hidden_sensitive_finding_never_changes_a_visible_one(self):
        """Why: D19 (spec test 25 superseded). **Gate closed, set explicitly on every
        call below**: this is the side where a hidden SOD1 record exists at all. It
        shares the SCAF4 symbol and must not change the visible SCAF4 finding in any way
        (partners, caveats, interpretation), because any difference would reveal it. The
        last block is the open default, where the record is simply shown and the two
        findings partner each other as any pair in one gene would."""
        recs = [rec(21, 33032000, 1, "G", "A", gene="SOD1:6647|SCAF4:57466",
                    **_dz("0000501")),
                rec(21, 33040000, 2, "G", "A", gene="SCAF4:57466", **_dz("0000502"))]
        gencc = [_ar("SCAF4", "MONDO:0000502")]
        with_hidden = self.world([("chr21", 33032000, None, "G", "A", "0/1"),
                                  ("chr21", 33040000, None, "G", "A", "0/1")], recs,
                                 gencc, "d19a")
        without = self.world([("chr21", 33040000, None, "G", "A", "0/1")], recs,
                             gencc, "d19b")
        shut = {"include_sensitive": False}
        a = one(call(with_hidden, **shut), "SCAF4")
        b = one(call(without, **shut), "SCAF4")
        self.assertEqual(a.model_dump_json(), b.model_dump_json())
        self.assertEqual(a.same_gene_partners, [])
        self.assertEqual(a.interpretation, "carrier")
        for kw in ({"gene": "SCAF4"}, {"gene": "scaf4", "min_stars": 1}):
            self.assertEqual(call(with_hidden, **kw, **shut).model_dump_json(),
                             call(without, **kw, **shut).model_dump_json(), kw)
        out = call(with_hidden, **shut)
        self.assertEqual(out.held_back.sensitive_genes, 1)       # unfiltered: counted
        self.assertIsNone(_SENS_RE.search(out.model_dump_json()))
        # the open side, which is now the default: both findings are there and pair up
        for opened in (call(with_hidden), call(with_hidden, include_sensitive=True)):
            f = next(x for x in opened.findings if x.clinvar.variation_id == 2)
            self.assertEqual(f.same_gene_partners, [1])
            self.assertEqual(f.interpretation, "two_variants_phase_unknown")
            self.assertEqual(opened.held_back.sensitive_genes, 0)

    def test_sensitive_and_one_star_counted_once(self):
        """Why: spec test 8. **Gate closed, explicitly**: only there is anything held
        back as sensitive. Each hidden finding sits in one bucket only, sensitive first,
        so the counts add up to what is hidden. With the gate open the same finding falls
        to the star bar instead, which is the only bucket left."""
        w = self.world([("chr13", 32900000, None, "C", "T", "0/1")],
                       [rec(13, 32900000, 1, "C", "T", gene="BRCA2:675", stars=1)],
                       [g("RECA")], "sens1")
        out = call(w, min_stars=2, include_sensitive=False)
        self.assertEqual((out.held_back.sensitive_genes, out.held_back.below_min_stars),
                         (1, 0))
        opened = call(w, min_stars=2)
        self.assertEqual((opened.held_back.sensitive_genes,
                          opened.held_back.below_min_stars), (0, 1))
        self.assertEqual(one(call(w, min_stars=1), "BRCA2").stars, 1)

    def test_unknown_dp_gq(self):
        """A VCF without DP or GQ yields NULL measurements, not low quality."""
        w = self.world([("chr1", 1000, None, "G", "A", "0/1", None, None)],
                       [rec(1, 1000, 1, "G", "A", gene="RECA:1", **_dz("0000101"))],
                       [_ar("RECA", "MONDO:0000101")], "nodp")
        f = one(call(w), "RECA")
        self.assertFalse(f.call.low_confidence)
        self.assertEqual((f.call.dp, f.call.gq), (None, None))
        self.assertNotIn("low_confidence_call", f.caveats)

    def test_empty_gencc_table(self):
        """Why: without GenCC there is no inheritance; the tool must say so and never
        guess a carrier reading (ACMG genes still use the bundled inheritance)."""
        w = self.world([("chr1", 1000, None, "G", "A", "0/1"),
                        ("chr5", 112175000, None, "C", "T", "0/1")],
                       [rec(1, 1000, 1, "G", "A", gene="RECA:1", **_dz("0000101")),
                        rec(5, 112175000, 2, "C", "T", gene="APC:324")],
                       [g("NOTINCATALOG")], "nogencc")
        out = call(w)
        self.assertIn("no GenCC inheritance data in this catalog", out.notes)
        self.assertEqual(one(out, "RECA").interpretation, "inheritance_not_determined")
        self.assertEqual(one(out, "RECA").inheritance, [])
        self.assertEqual(one(out, "APC").interpretation, "dominant_variant_present")

    def test_acmg_degraded_ar_gene_uses_gencc_alone(self):
        """Why: with the ACMG list missing, an ACMG recessive gene still gets its reading
        from GenCC."""
        w = self.world([("chr1", 45797228, None, "C", "T", "0/1")],
                       [rec(1, 45797228, 3, "C", "T", gene="MUTYH:4595", **_dz("0012041"))],
                       [_ar("MUTYH", "MONDO:0012041")], "mutyhdeg")
        clinical._ACMG_CACHE = None
        with mock.patch.object(clinical, "ACMG_PATH", os.path.join(self.tmp, "none.json")), \
                self.assertLogs("genoscope.acmg", "ERROR"):
            f = one(call(w), "MUTYH")
        clinical._ACMG_CACHE = None
        self.assertEqual(f.interpretation, "carrier")
        self.assertIsNone(f.genes[0].on_acmg_list)


_X = 50_000_000
X_GENCC = [g("XLG", "X-linked", "MONDO:0000301"), _ar("PARG", "MONDO:0000302"),
           g("XLH", "X-linked", "MONDO:0000303"), _ar("RECA", "MONDO:0000101")]
X_RECORDS = [rec("X", _X, 1, "G", "A", gene="XLG:1", **_dz("0000301")),
             rec("X", 100000, 2, "G", "A", gene="PARG:2", **_dz("0000302")),
             rec("X", 60_000_000, 3, "G", "A", gene="XLH:3", **_dz("0000303"))]
X_GENOME = [("chrX", _X, None, "G", "A", "1/1"), ("chrX", 100000, None, "G", "A", "1/1"),
            ("chrX", 60_000_000, None, "G", "A", "0/1")]


class SexChromosomeTests(_World):
    def test_x_in_male_female_and_undetermined(self):
        """Why: spec test 12 / D12. In a genome inferred male a non-PAR X call is the only
        copy (hemizygous); in a female or undetermined genome zygosity stays as called;
        PAR positions behave like autosomes."""
        for sex, zyg, token in (("male", "hemizygous", "x_linked_hemizygous"),
                                ("female", "homozygous", "consistent_with_affected"),
                                ("undetermined", "homozygous", "consistent_with_affected")):
            w = self.world(X_GENOME, X_RECORDS, X_GENCC, f"x_{sex}", sex=sex)
            with mock.patch.object(clinical, "variant_stats",
                                   side_effect=AssertionError("live scan")):
                out = call(w)
            self.assertEqual(out.sex_check.inferred, sex)
            f = one(out, "XLG")
            self.assertEqual((f.zygosity, f.interpretation), (zyg, token), sex)
            self.assertEqual(one(out, "PARG").zygosity, "homozygous", sex)
            h = one(out, "XLH")
            self.assertEqual(h.interpretation, "x_linked_heterozygous", sex)
            self.assertEqual("x_het_in_male" in h.caveats, sex == "male", sex)
            self.assertNotIn(LIVE_NOTE, out.notes)

    def test_live_fallback_runs_when_no_stored_stats(self):
        """Why: positive control for the tests below: with a non-PAR chrX match and no
        stored stats, the live scan is what supplies the sex check (and is noted)."""
        w = self.world(X_GENOME, X_RECORDS, X_GENCC, "x_live")
        real = clinical.variant_stats
        with mock.patch.object(clinical, "variant_stats", side_effect=real) as m:
            out = call(w)
        m.assert_called()
        self.assertIn(LIVE_NOTE, out.notes)
        self.assertIsNotNone(out.sex_check)

    def test_sex_check_not_computed_without_non_par_x_match(self):
        """Why: the live scan is slow on a 4.87M-row genome; it must run only when a
        non-PAR chrX match exists (spec test 12/12b)."""
        auto = self.world([("chr1", 1000, None, "G", "A", "0/1")],
                          [rec(1, 1000, 1, "G", "A", gene="RECA:1", **_dz("0000101"))],
                          X_GENCC, "x_none")
        par = self.world([("chrX", 100000, None, "G", "A", "1/1")], X_RECORDS[1:2],
                         X_GENCC, "x_par")
        for w in (auto, par):
            with mock.patch.object(clinical, "variant_stats",
                                   side_effect=AssertionError("live scan")) as m:
                out = call(w)
            m.assert_not_called()
            self.assertIsNone(out.sex_check)

    def test_sex_check_emitted_when_the_only_x_match_is_held_back(self):
        """Why: spec 12b. Partners and the X-linked ACMG rules need the sex check even
        when that finding is later held back; it carries no gene or condition."""
        w = self.world([("chrX", _X, None, "G", "A", "1/1")],
                       [rec("X", _X, 1, "G", "A", gene="XLG:1", stars=1)],
                       X_GENCC, "x_held", sex="male")
        out = call(w, min_stars=2)      # the finding has one star; the floor shows it
        self.assertEqual(out.findings, [])
        self.assertEqual(out.held_back.below_min_stars, 1)
        self.assertEqual(out.sex_check.inferred, "male")

    def test_x_linked_acmg_rules(self):
        """Why: spec test 15. GLA heterozygotes are reportable; a single ABCD1
        heterozygote is not, but a hemizygous male is."""
        recs = [rec("X", 100653000, 1, "G", "A", gene="GLA:2717"),
                rec("X", 152990000, 2, "G", "A", gene="ABCD1:215")]
        gencc = [g("GLA", "X-linked", "MONDO:0010526"), g("ABCD1", "X-linked", "MONDO:0018544")]
        het = self.world([("chrX", 100653000, None, "G", "A", "0/1"),
                          ("chrX", 152990000, None, "G", "A", "0/1")], recs, gencc,
                         "xl_f", sex="female")
        out = call(het)
        self.assertIs(one(out, "GLA").genes[0].acmg_rule_met, True)
        self.assertIs(one(out, "ABCD1").genes[0].acmg_rule_met, False)
        male = self.world([("chrX", 100653000, None, "G", "A", "1/1"),
                           ("chrX", 152990000, None, "G", "A", "1/1")], recs, gencc,
                          "xl_m", sex="male")
        out = call(male)
        self.assertIs(one(out, "GLA").genes[0].acmg_rule_met, True)
        a = one(out, "ABCD1")
        self.assertEqual(a.zygosity, "hemizygous")
        self.assertIs(a.genes[0].acmg_rule_met, True)


class SensitiveGeneQueryTests(_World):
    """D14/D17: a direct query for a sensitive gene with the gate closed must not
    reveal, by any field, whether the person has a finding in it. Since D29 the gate is
    closed only when the caller says so, so every call in this class passes
    `include_sensitive=False`: the guarantee is now about that side, and it has to hold
    there exactly as it held when it was the default."""

    _built = None

    def _worlds(self):
        if SensitiveGeneQueryTests._built is None:
            SensitiveGeneQueryTests._built = self._build_worlds()
        return SensitiveGeneQueryTests._built

    def _build_worlds(self):
        hfe = rec(*C282Y[:2], 1, *C282Y[2:], gene="HFE:3077", **_dz("0021001"))
        hfe_row = ("chr6", 26093141, None, "G", "A", "0/1")
        brca = lambda stars: rec(13, 32900000, 2, "C", "T", gene="BRCA2:675", stars=stars)
        site = ("chr13", 32900000, None, "C", "T")
        gencc = [_ar("HFE", "MONDO:0021001"), g("BRCA2", "Autosomal dominant",
                                                 "MONDO:0700269")]
        specs = {"two_star": ([hfe_row, site + ("0/1",)], [hfe, brca(2)]),
                 "one_star": ([hfe_row, site + ("0/1",)], [hfe, brca(1)]),
                 "not_carried": ([hfe_row], [hfe, brca(2)]),
                 "not_in_catalog": ([hfe_row, site + ("0/1",)], [hfe]),
                 "no_call": ([hfe_row, site + ("./.",)], [hfe, brca(2)])}
        return {k: self.world(gen, recs, gencc, f"d14_{k}") for k, (gen, recs) in
                specs.items()}

    def test_direct_query_is_identical_across_worlds(self):
        """Why: D14. If the answer to gene='BRCA2' differed in any byte between a person
        with and without a BRCA2 finding, the gate would be meaningless. D29 did not
        touch this: a caller who passes include_sensitive=False still gets one fixed
        response, and the five worlds below (2-star, 1-star, not carried, not in the
        catalog, no-call) must still be indistinguishable."""
        worlds = self._worlds()
        shut = {"include_sensitive": False}
        for kw in ({"gene": "BRCA2", **shut}, {"gene": "brca2", **shut},
                   {"gene": "BRCA2", "acmg_only": True, **shut},
                   {"gene": "BRCA2", "min_stars": 1, **shut}):
            dumps = {k: call(w, **kw).model_dump_json() for k, w in worlds.items()}
            self.assertEqual(len(set(dumps.values())), 1, (kw, dumps))
            out = call(worlds["two_star"], **kw)
            self.assertEqual(out.findings, [])
            self.assertEqual(out.total_matches, 0)
            self.assertEqual((out.held_back.sensitive_genes, out.held_back.below_min_stars),
                             (0, 0))
            self.assertIsNone(out.held_back.sensitive_genes_call)
            self.assertEqual(out.next, [])
            self.assertIn(clinical.SENSITIVE_GENE_QUERY_NOTE, out.notes)
            self.assertNotIn("no matching", out.model_dump_json().lower())
            self.assertNotIn("in this catalog", out.model_dump_json())
        # the open side, which is now the default: gene='BRCA2' answers the question
        for kw in ({}, {"include_sensitive": True}):
            self.assertEqual(len(one(call(worlds["two_star"], gene="BRCA2", **kw),
                                     "BRCA2").genes), 1, kw)
            self.assertEqual(call(worlds["not_carried"], gene="BRCA2", **kw).findings,
                             [], kw)
            self.assertNotIn(clinical.SENSITIVE_GENE_QUERY_NOTE,
                             call(worlds["two_star"], gene="BRCA2", **kw).notes, kw)

    def test_the_d14_identity_needs_the_caller_to_close_the_gate(self):
        """Why: D29 moved this guarantee from a default to a choice, and the difference
        has to be visible in a test. With the gate open the two worlds answer
        differently -- that is the whole point of the flip -- so the identity above is
        not an accident of the fixtures but a property of the closed gate."""
        worlds = self._worlds()
        a = call(worlds["two_star"], gene="BRCA2").model_dump_json()
        b = call(worlds["not_carried"], gene="BRCA2").model_dump_json()
        self.assertNotEqual(a, b)
        self.assertEqual(
            call(worlds["two_star"], gene="BRCA2",
                 include_sensitive=False).model_dump_json(),
            call(worlds["not_carried"], gene="BRCA2",
                 include_sensitive=False).model_dump_json())

    def test_only_the_unfiltered_query_counts_hidden_findings(self):
        """Why: D18 (replaces D17's count under acmg_only). **Gate closed, explicitly.**
        The unfiltered query counts hidden sensitive findings; acmg_only does not,
        because there the count can only mean BRCA1/BRCA2."""
        w = self._worlds()["two_star"]
        shut = {"include_sensitive": False}
        self.assertEqual(call(w, **shut).held_back.sensitive_genes, 1)
        out = call(w, acmg_only=True, **shut)
        self.assertEqual(out.held_back.sensitive_genes, 0)
        self.assertIsNone(_SENS_RE.search(out.model_dump_json()))
        self.assertEqual(out.model_dump_json(),
                         call(self._worlds()["not_carried"], acmg_only=True,
                              **shut).model_dump_json())


class ReviewFixTests(_World):
    """Fixes after review: D18-D24, the capped last page, the per-finding hook and the
    catalog checks."""

    # hidden (sensitive) records, modelled on the review repros
    HIDDEN = [rec(17, 41245000, 55102, "C", "T", gene="BRCA1:672|LOC126862571:126862571",
                  **_dz("0011450")),
              rec(21, 33032000, 2138372, "G", "A", gene="SOD1:6647|SOD1-DT:105372790",
                  **_dz("0007103")),
              rec(12, 40700000, 1936, "G", "A", gene="LRRK2:120892", **_dz("0008199")),
              rec(1, 155205000, 4290, "G", "A", gene="GBA1:2629|LOC106627981:106627981",
                  stars=1, **_dz("0009265"))]
    HIDDEN_ROWS = [("chr17", 41245000, None, "C", "T", "0/1"),
                   ("chr21", 33032000, None, "G", "A", "0/1"),
                   ("chr12", 40700000, None, "G", "A", "0/1"),
                   ("chr1", 155205000, None, "G", "A", "0/1"),
                   ("chr13", 32900000, None, "C", "T", "./.")]
    VISIBLE = [rec(13, 88876130, 3778958, "AAAT", "A", gene="LINC00373:106480429",
                   stars=1, cond="BRCA2-related_cancer_predisposition",
                   disdb="MONDO:MONDO:0700269,MedGen:CN377758"),
               rec(17, 41300000, 9001, "G", "A", gene="LOC126862571:126862571"),
               rec(21, 33100000, 9002, "G", "A", gene="SOD1-DT:105372790", stars=1),
               rec(1, 155300000, 9003, "G", "A", gene="LOC106627981:106627981", stars=3),
               rec(5, 112175000, 9004, "C", "T", gene="APC:324", mc="SO:0001587|nonsense"),
               rec(6, 26093141, 9005, "G", "A", gene="HFE:3077", stars=1, **_dz("0021001"))]
    VISIBLE_ROWS = [("chr13", 88876130, None, "AAAT", "A", "0/1"),
                    ("chr17", 41300000, None, "G", "A", "0/1"),
                    ("chr21", 33100000, None, "G", "A", "0/1"),
                    ("chr1", 155300000, None, "G", "A", "1/1"),
                    ("chr5", 112175000, None, "C", "T", "0/1"),
                    ("chr6", 26093141, None, "G", "A", "0/1")]
    GENCC = [_ar("HFE", "MONDO:0021001"), g("APC", "Autosomal dominant", "MONDO:0021055")]

    _d18 = None

    def _d18_worlds(self):
        if ReviewFixTests._d18 is None:
            recs = self.HIDDEN + self.VISIBLE + [rec(13, 32900000, 2, "C", "T",
                                                     gene="BRCA2:675")]
            ReviewFixTests._d18 = (
                self.world(self.HIDDEN_ROWS + self.VISIBLE_ROWS, recs, self.GENCC, "d18a"),
                self.world(self.VISIBLE_ROWS, recs, self.GENCC, "d18b"))
        return ReviewFixTests._d18

    def test_filtered_queries_are_identical_with_and_without_hidden_findings(self):
        """Why: D18. A filtered query that reported a hidden count, a note or a call that
        depends on it would reveal a sensitive finding: acmg_only can only mean
        BRCA1/BRCA2, and a co-listed symbol (LOC126862571 with BRCA1, SOD1-DT with SOD1,
        LOC106627981 with GBA1) points at its neighbour. Every filtered answer must be
        byte-identical whether or not the person has the hidden finding. **Every call
        here closes the gate explicitly** (D29): that is the side on which a hidden
        finding exists, so it is the side this guarantee is about."""
        with_hidden, without = self._d18_worlds()
        shut = {"include_sensitive": False}
        filters = [{"gene": "LOC126862571"}, {"gene": "loc126862571"},
                   {"gene": "SOD1-DT"}, {"gene": "LOC106627981"}, {"acmg_only": True},
                   {"gene": "LOC126862571", "acmg_only": True}, {"gene": "APC"},
                   {"gene": "LINC00373"}]      # D26: a withheld condition name
        def visible_pages(paths, kw):
            pages = []
            while kw:
                out = call(paths, **kw)
                self.assertEqual(out.held_back.sensitive_genes, 0, kw)
                self.assertIsNone(out.held_back.sensitive_genes_call, kw)
                self.assertFalse(any("include_sensitive=True" in n for n in out.next), kw)
                self.assertEqual(sum(n.startswith(D18_SENTENCE[:40]) for n in out.notes), 1, kw)
                current = out.model_dump_json()
                kw = next_args(out) if out.more_results else {}
                if kw:
                    # Each fixture has its own generation. Verify each token
                    # by following it before comparing the two sequences.
                    self.assertIn(out.next[-1], out.more_results)
                    current = current.replace(kw["continuation"], "<continuation>")
                pages.append(current)
            return pages

        for f, stars, pg in itertools.product(filters, (1, 2, 3, 4), [{}, {"limit": 1}]):
            kw = dict(f, min_stars=stars, **pg, **shut)
            self.assertEqual(visible_pages(with_hidden, kw), visible_pages(without, kw), kw)
        out = call(with_hidden, gene="SOD1-DT", min_stars=1, **shut)
        self.assertIn(D18_SENTENCE.format(
            call="clinical_variants(gene='SOD1-DT')"), out.notes)
        self.assertEqual([f.clinvar.variation_id for f in out.findings], [9002])
        # the unfiltered query is the one place the hidden findings are counted; the
        # hidden no-call site (BRCA2) is not counted as a no-call either
        out = call(with_hidden, **shut)
        self.assertEqual(out.held_back.sensitive_genes, 4)
        self.assertFalse(any("no-call" in n for n in out.notes))
        self.assertEqual(call(without, **shut).held_back.sensitive_genes, 0)
        # the review repro: BRCA1 + SOD1 + LRRK2 het, acmg_only used to count 1 (BRCA1).
        # min_stars=2: HFE's record has one star, and at the floor (the default since
        # 2026-12-13) it joins the page and buries the single-finding assertion.
        out = call(with_hidden, acmg_only=True, min_stars=2, **shut)
        self.assertEqual([f.genes[0].symbol for f in out.findings], ["APC"])
        self.assertEqual(out.held_back.sensitive_genes, 0)
        # the open default: the filtered answers now differ between the two worlds,
        # because the findings are shown rather than withheld
        self.assertNotEqual(call(with_hidden, acmg_only=True).model_dump_json(),
                            call(without, acmg_only=True).model_dump_json())
        self.assertFalse([n for n in call(with_hidden, acmg_only=True).notes
                          if n.startswith(D18_SENTENCE[:40])])

    def test_readthrough_symbol_does_not_pair(self):
        """Why: D20. NPHP3 VCV 2632 and UBA5 VCV 3683148 both list the readthrough
        NPHP3-ACAD11; pairing them through it said "two variants in this gene" about two
        different genes, and replaced two carrier readings."""
        recs = [rec(3, 132400000, 2632, "G", "A",
                    gene="NPHP3:27031|NPHP3-ACAD11:100532724", **_dz("0000801")),
                rec(3, 132380000, 3683148, "G", "A",
                    gene="UBA5:79876|NPHP3-ACAD11:100532724", **_dz("0000802"))]
        w = self.world([("chr3", 132400000, None, "G", "A", "0/1"),
                        ("chr3", 132380000, None, "G", "A", "0/1")], recs,
                       [_ar("NPHP3", "MONDO:0000801"), _ar("UBA5", "MONDO:0000802")], "d20")
        out = call(w)
        for sym in ("NPHP3", "UBA5"):
            f = one(out, sym)
            self.assertEqual(f.same_gene_partners, [], sym)
            self.assertEqual(f.interpretation, "carrier", sym)

    def test_truncating_rule_without_a_recorded_consequence(self):
        """Why: D22. TTN VCV 47115 has no MC in ClinVar; reporting "this variant is not
        truncating" would state something nobody recorded."""
        w = self.world([("chr2", 179400000, None, "G", "A", "0/1"),
                        ("chr2", 179500000, None, "G", "A", "0/1")],
                       [rec(2, 179400000, 47115, "G", "A", gene="TTN:7273", mc=None),
                        rec(2, 179500000, 47116, "G", "A", gene="TTN:7273")],
                       [g("TTN", "Autosomal dominant", "MONDO:0000001")], "d22")
        out = call(w)
        f = next(x for x in out.findings if x.clinvar.variation_id == 47115)
        self.assertIsNone(f.genes[0].acmg_rule_met)
        self.assertEqual(f.genes[0].acmg_rule_note, D22_NOTE)
        self.assertIn(D22_NOTE, f.caveat_text)
        self.assertFalse(f.acmg_reportable)
        f = next(x for x in out.findings if x.clinvar.variation_id == 47116)
        self.assertIs(f.genes[0].acmg_rule_met, False)
        self.assertEqual(f.genes[0].acmg_rule_note, _LIT_SENTENCES["truncating_only"])

    def test_listed_modes_cover_every_mode_used(self):
        """Why: D23. Rows 9 and 10 say the modes are "listed beside the finding"; MIXB
        (GenCC AD and AR, no condition match) used to list nothing. Property over the
        fixtures: every mode in M or G is listed, and row 9 never has an empty list."""
        seen, orig = [], clinical._render

        def spy(result, *a):
            out = orig(result, *a)
            seen.append((result.modes.matched | result.modes.all_modes, out))
            return out
        d21 = self.world([("chr16", 15800000, None, "G", "A", "0/1")],
                         [rec(16, 15800000, 1252066, "G", "A", gene="MYH11:4629",
                              **_dz("0000601"))],
                         [g("MYH11", "Autosomal dominant", "MONDO:0000600"),
                          _ar("MYH11", "MONDO:0000601")], "d23_myh11")
        with mock.patch.object(clinical, "_render", spy):
            for w in (self.W, d21, *self._d18_worlds()):
                call(w, min_stars=1, limit=25, include_sensitive=True)
        self.assertGreater(len(seen), 15)
        tokens = set()
        for used, f in seen:
            listed = {m for e in f.inheritance for m in e.modes}
            self.assertLessEqual(used, listed, (f.id, used, listed))
            tokens.add(f.interpretation)
            if f.interpretation in ("single_variant_recessive_or_dominant_unclear",
                                    "inheritance_not_determined") and used:
                self.assertTrue(f.inheritance, f.id)
        self.assertIn("single_variant_recessive_or_dominant_unclear", tokens)
        f = one(call(self.W), "MIXB")
        self.assertEqual([e.model_dump() for e in f.inheritance],
                         [{"condition": None, "gene": "MIXB", "modes": ["AD", "AR"],
                           "source": "gencc_gene_all_modes"}])

    def test_condition_not_specified_only_without_any_named_condition(self):
        """Why: D24. A third of real records list not_provided beside a named condition;
        the caveat belongs only where no condition is named at all."""
        recs = [rec(4, 1000, 1, "G", "A", gene="RECA:1", cond="Named_disease|not_provided",
                    disdb="MONDO:MONDO:0000101|."),
                rec(4, 2000, 2, "G", "A", gene="RECB:2", cond="not_provided|not_specified",
                    disdb=".|.")]
        w = self.world([("chr4", 1000, None, "G", "A", "0/1"),
                        ("chr4", 2000, None, "G", "A", "0/1")], recs,
                       [_ar("RECA", "MONDO:0000101"), _ar("RECB", "MONDO:0000102")], "d24")
        out = call(w)
        self.assertNotIn("condition_not_specified", one(out, "RECA").caveats)
        self.assertIn("condition_not_specified", one(out, "RECB").caveats)

    def test_filtered_page_replays_quoted_input_and_rejects_changed_gates(self):
        rows = [("chr7", 1000 + i, None, "G", "A", "0/1") for i in range(3)]
        records = [rec(7, 1000 + i, 70000 + i, "G", "A", gene="GEN'E:1", stars=stars)
                   for i, stars in enumerate([1, 2, 3])]
        world = self.world(rows, records, [], "quoted")
        filters = dict(gene="gen'e", min_stars=2, include_sensitive=False,
                       show_withheld_condition_names=True, limit=1)
        first = call(world, **filters)
        self.assertEqual(first.total_matches, 2)
        self.assertIn(first.next[-1], first.more_results)
        request = next_args(first)
        self.assertEqual(request, dict(filters, offset=1, continuation=request["continuation"]))
        rest = call(world, **request)
        self.assertIsNone(rest.more_results)
        self.assertNotEqual(first.findings[0].id, rest.findings[0].id)
        with mock.patch.object(clinical, "_matches", side_effect=AssertionError("read rows")):
            for change in (dict(gene="OTHER"), dict(min_stars=1), dict(acmg_only=True),
                           dict(include_sensitive=True), dict(show_withheld_condition_names=False),
                           dict(limit=2), dict(offset=2)):
                with self.subTest(change=change):
                    error = call(world, **(request | change))
                    self.assertEqual(error.error_type, "invalid_continuation")

    def test_capped_pages_walk_every_finding_once(self):
        """Why: a capped last page used to drop its paging call, silently losing the
        shed findings, and the truncation text named the wrong range past offset 0.
        Following `next` from the first page must reach all 60 findings exactly once,
        every page within the budget."""
        recs = [rec(7, 1000 + i, 70000 + i, "G", "A", gene=f"GEN{i:02d}:{i + 1}",
                    cond=f"Long_named_condition_number_{i}_" + "x" * 120)
                for i in range(60)]
        w = self.world([("chr7", 1000 + i, None, "G", "A", "0/1") for i in range(60)],
                       recs, [], "walk")
        full = []
        with budget(10 ** 6):
            kw = {"limit": 25}
            for _ in range(3):
                out = call(w, **kw)
                full.extend(f.id for f in out.findings)
                kw = next_args(out) if out.more_results else {}
        self.assertEqual(len(full), 60)
        visited, kw, pages = [], {"limit": 25}, 0
        while True:
            with budget(20000):
                out = call(w, **kw)
            self.assertIsInstance(out, clinical.ClinicalVariantsOut)
            self.assertLessEqual(len(out.model_dump_json()), 20000)
            o = kw.get("offset", 0)
            if out.truncated:
                self.assertTrue(out.truncation.startswith(
                    f"response capped at 20000 chars: returned matches {o + 1}-"
                    f"{o + out.returned} of 60; continue from offset={o + out.returned}"))
            visited += [f.id for f in out.findings]
            pages += 1
            nxt = [n for n in out.next if n.startswith("clinical_variants(")]
            if not nxt:
                break
            self.assertEqual(len(nxt), 1)
            call_ = ast.parse(nxt[0], mode="eval").body
            kw = {k.arg: ast.literal_eval(k.value) for k in call_.keywords}
            self.assertEqual(kw["offset"], o + out.returned)
        self.assertEqual(visited, full)
        self.assertGreater(pages, 3)

    def test_finding_hook_matches_the_genome_row(self):
        """Why: query_variant(rsid=...) looks up the genome's own rsid column. HFE C282Y
        stored with no rsID in the genome gave not_found, so the hook uses the rsID only
        when the genome row carries that same rsID."""
        recs = [rec(6, 26093141, 9, "G", "A", gene="HFE:3077", rs="1800562",
                    **_dz("0021001")),
                rec(1, 1000, 1, "G", "A", gene="RECA:1", rs="1001"),
                rec(1, 2000, 2, "G", "A", gene="RECB:2", rs="2002"),
                rec(1, 3000, 3, "G", "A", gene="RECC:3")]
        w = self.world([("chr6", 26093141, None, "G", "A", "1/1"),
                        ("chr1", 1000, "rs1001", "G", "A", "0/1"),
                        ("chr1", 2000, "rs5555", "G", "A", "0/1"),
                        ("chr1", 3000, "rs7777", "G", "A", "0/1")], recs, [], "hook")
        out = call(w)
        want = {"HFE": ("rs1800562", "query_variant(chrom='chr6', pos=26093141)"),
                "RECA": ("rs1001", "query_variant(rsid='rs1001')"),
                "RECB": ("rs2002", "query_variant(chrom='chr1', pos=2000)"),
                "RECC": ("rs7777", "query_variant(rsid='rs7777')")}
        for sym, (rsid, hook) in want.items():
            f = one(out, sym)
            self.assertEqual((f.rsid, f.next), (rsid, [hook]), sym)

    def test_unknown_build_and_read_errors_are_structured(self):
        """Why: a catalog from an older build, or one that breaks mid-read, must give the
        same clear "unknown build" error with the build command, never a raw exception
        or an empty answer."""
        def bad(name, sql):
            path = os.path.join(self.tmp, name)
            shutil.copy(self.W["clinvar"], path)
            with closing(sqlite3.connect(path)) as c:
                c.execute(sql)
                c.commit()
            return path

        def assert_unknown(out, label):
            self.assertIsInstance(out, ErrorOut, label)
            self.assertEqual(out.error_type, "error", label)
            self.assertEqual(out.message,
                             "the ClinVar catalog is unreadable or from an unknown build")
            self.assertIn("build_clinvar.py", out.suggestion)
        old_cols = bad("oldcols.db", "ALTER TABLE variants DROP COLUMN af_esp")
        old_schema = bad("oldschema.db", "UPDATE meta SET value='0' WHERE key='schema_version'")
        for path in (old_cols, old_schema):
            assert_unknown(call(dict(self.W, clinvar=path)), path)
            # rejected by the pre-check itself, before any finding is read
            with use(dict(self.W, clinvar=path)), self.assertRaises(GenoscopeError):
                clinical._open_catalog()
        # SQLite allows a blob in a text column. Never display it as a valid annotation.
        bad_status = bad("invalid-status.db", "UPDATE variants SET review_status=x'00'")
        assert_unknown(call(dict(self.W, clinvar=bad_status)), "binary review status")
        # a damaged data page: the pre-check passes, the join then fails
        corrupt = os.path.join(self.tmp, "corrupt.db")
        shutil.copy(self.W["clinvar"], corrupt)
        with closing(sqlite3.connect(corrupt)) as c:
            page = c.execute("PRAGMA page_size").fetchone()[0]
            root = c.execute("SELECT rootpage FROM sqlite_master WHERE name='variants'"
                             ).fetchone()[0]
        with open(corrupt, "r+b") as fh:
            fh.seek((root - 1) * page)
            fh.write(b"\xff" * page)
        assert_unknown(call(dict(self.W, clinvar=corrupt)), "corrupt")
        for target in ("_matches", "_enrich"):
            with mock.patch.object(clinical, target,
                                   side_effect=sqlite3.DatabaseError("malformed")):
                assert_unknown(call(self.W), target)


class SensitiveConditionNameTests(_World):
    """D26: the gate keys on the record's own genes, so a condition name that names a
    sensitive gene used to print it unasked. Since D29 the redaction happens only on a
    call that passes `include_sensitive=False`, so every test here that is about the
    redaction closes the gate explicitly; the one test about the open side says so."""

    # modelled on the real records named in the review (release 2026-12-08):
    # VCV 3778958 LINC00373, 3778949 / 3778959 NALF1, 3778953 TMEM132E all carry
    # "BRCA2-related cancer predisposition" at 1 star; VCV 1112 is a legitimate 2-star
    # SPG11 record one of whose eight conditions is "Cerebral amyloid angiopathy,
    # APP-related".
    BRCA2_COND = dict(cond="BRCA2-related_cancer_predisposition",
                      disdb="MONDO:MONDO:0700269,MedGen:CN377758")
    RECORDS = [
        rec(13, 88876130, 3778958, "AAAT", "A", gene="LINC00373:106480429", stars=1,
            **BRCA2_COND),
        rec(13, 108121479, 3778949, "ACT", "A", gene="NALF1:84657", stars=1, **BRCA2_COND),
        rec(17, 32930563, 3778953, "C", "CTT", gene="TMEM132E:124842", stars=1,
            **BRCA2_COND),
        rec(15, 44949427, 1112, "CAT", "C", gene="SPG11:80208",
            cond="Hereditary_spastic_paraplegia_11|Cerebral_amyloid_angiopathy,_APP-related"
                 "|SPG11-related_disorder",
            disdb="MONDO:MONDO:0011445,MedGen:C1858479|MONDO:MONDO:0011583,"
                  "MedGen:C2751536|."),
        rec(2, 500000, 3778960, "G", "A", gene="NOTAGENE:1", stars=1,
            cond="NOTBRCA2X_syndrome|FUSION_of_vertebrae", disdb=".|."),
    ]
    ROWS = [("chr13", 88876130, None, "AAAT", "A", "0/1"),
            ("chr13", 108121479, None, "ACT", "A", "0/1"),
            ("chr17", 32930563, None, "C", "CTT", "0/1"),
            ("chr15", 44949427, None, "CAT", "C", "0/1"),
            ("chr2", 500000, None, "G", "A", "0/1")]
    GENCC = [_ar("SPG11", "MONDO:0011445")]

    _w = None

    def w(self):
        if SensitiveConditionNameTests._w is None:
            SensitiveConditionNameTests._w = self.world(self.ROWS, self.RECORDS,
                                                        self.GENCC, "d26")
        return SensitiveConditionNameTests._w

    def test_whole_word_matching_only(self):
        """Why: D26 withholds a name that names the gene, not every name that happens to
        contain the letters; withholding "NOTBRCA2X" would hide an unrelated condition,
        and missing "brca2-related" would print the gene."""
        for text in ("BRCA2-related cancer predisposition", "brca2-related cancer",
                     "Cerebral amyloid angiopathy, APP-related", "GBA1-related disorder",
                     "Gaucher disease (GBA)", "SOD1-related disorder",
                     "Breast cancer, BRCA1"):
            self.assertTrue(clinical.names_sensitive_gene(text), text)
        for text in ("NOTBRCA2X syndrome", "FUSION of vertebrae", "GBA12-related",
                     "Familial cancer of breast", "APPENDICITIS", "XGRN", "", None):
            self.assertFalse(clinical.names_sensitive_gene(text), text)

    def test_each_record_kind_withholds_only_the_offending_name(self):
        """Why: the repro. With the gate closed these five records printed BRCA2 and APP
        unasked; the finding, its gene, its other conditions and its reading must stay.
        **Gate closed, explicitly**: the redaction exists only for the caller who asked
        for these genes to be left out."""
        out = call(self.w(), min_stars=1, limit=25, include_sensitive=False)
        self.assertEqual(len(out.findings), 5)
        self.assertEqual(out.held_back.sensitive_genes, 0)
        for sym in ("LINC00373", "NALF1", "TMEM132E"):
            f = one(out, sym)
            self.assertEqual([c.model_dump() for c in f.conditions],
                             [{"name": D26_PHRASE, "mondo": None, "medgen": None}], sym)
            self.assertEqual(f.genes[0].symbol, sym)
            self.assertEqual(f.interpretation, "inheritance_not_determined", sym)
        spg11 = one(out, "SPG11")        # a legitimate 2-star finding, kept in full
        self.assertEqual([c.name for c in spg11.conditions],
                         ["Hereditary spastic paraplegia 11", D26_PHRASE,
                          "SPG11-related disorder"])
        self.assertEqual(spg11.conditions[0].medgen, "MedGen:C1858479")
        self.assertEqual(spg11.interpretation, "carrier")
        # the inheritance list is the second place a condition name reaches the output
        self.assertIn(D26_PHRASE, [e.condition for e in spg11.inheritance])
        self.assertIn("Hereditary spastic paraplegia 11",
                      [e.condition for e in spg11.inheritance])
        self.assertEqual([c.name for c in one(out, "NOTAGENE").conditions],
                         ["NOTBRCA2X syndrome", "FUSION of vertebrae"])
        self.assertIsNone(_SENS_RE.search(out.model_dump_json()))

    def test_nothing_is_withheld_with_the_gate_open(self):
        """Why: the opt-in is what the withholding waits for; once given, the person sees
        the real names and ids. **Open is the default since D29**, so the first call here
        passes nothing at all and must come out the same as the explicit one."""
        self.assertEqual(call(self.w(), min_stars=1, limit=25).model_dump_json(),
                         call(self.w(), min_stars=1, limit=25,
                              include_sensitive=True).model_dump_json())
        out = call(self.w(), min_stars=1, limit=25, include_sensitive=True)
        names = [c.name for f in out.findings for c in f.conditions]
        self.assertNotIn(D26_PHRASE, names)
        self.assertIn("BRCA2-related cancer predisposition", names)
        self.assertIn("Cerebral amyloid angiopathy, APP-related", names)
        f = one(out, "LINC00373")
        self.assertEqual((f.conditions[0].mondo, f.conditions[0].medgen),
                         ("MONDO:0700269", "MedGen:CN377758"))
        spg11 = one(out, "SPG11")
        self.assertEqual([c.name for c in spg11.conditions][1],
                         "Cerebral amyloid angiopathy, APP-related")
        self.assertIn("Cerebral amyloid angiopathy, APP-related",
                      [e.condition for e in spg11.inheritance])
        self.assertNotIn(D26_PHRASE, [e.condition for e in spg11.inheritance])

    def test_withholding_keeps_the_pair_identical(self):
        """Why: D18/D26 together. The replacement depends only on the record, so a world
        with a hidden BRCA1 finding must still answer a filtered query byte for byte as
        the world without one. **Gate closed, explicitly**, on every call."""
        hidden = rec(17, 41245000, 55102, "C", "T", gene="BRCA1:672", **_dz("0011450"))
        row = ("chr17", 41245000, None, "C", "T", "0/1")
        a = self.world(self.ROWS + [row], self.RECORDS + [hidden], self.GENCC, "d26a")
        b = self.world(self.ROWS, self.RECORDS + [hidden], self.GENCC, "d26b")
        shut = {"include_sensitive": False}
        for kw in ({"gene": "LINC00373", "min_stars": 1}, {"gene": "SPG11"},
                   {"acmg_only": True}, {"gene": "NALF1", "min_stars": 1, "limit": 1}):
            x, y = call(a, **kw, **shut), call(b, **kw, **shut)
            self.assertEqual(x.model_dump_json(), y.model_dump_json(), kw)
            self.assertIsNone(_SENS_RE.search(x.model_dump_json()), kw)
        self.assertEqual(call(a, min_stars=1, **shut).held_back.sensitive_genes, 1)
        self.assertEqual(call(a, min_stars=1).held_back.sensitive_genes, 0)   # open

    def test_malformed_hidden_row_does_not_change_the_error_path(self):
        """Why: D27. A BRCA1 row with dp 12.5 or 'abc' made clinical_variants(gene='HFE')
        raise where the pair without it answered: the presence of a hidden finding must
        not be visible through an error either. **Gate closed, explicitly**: with the
        gate open there is no hidden row to hide, so that is the side under test."""
        hfe = rec(6, 26093141, 9, "G", "A", gene="HFE:3077", **_dz("0021001"))
        hfe_row = ("chr6", 26093141, None, "G", "A", "1/1", 30, 50)
        brca = rec(17, 41245000, 55102, "C", "T", gene="BRCA1:672", **_dz("0011450"))
        recs = [hfe, brca]
        gencc = self.GENCC + [_ar("HFE", "MONDO:0021001")]
        clean = self.world([hfe_row], recs, gencc, "d27_none")
        shut = {"include_sensitive": False}
        for i, dp in enumerate((12.5, "abc")):
            bad = self.world([hfe_row, ("chr17", 41245000, None, "C", "T", "0/1", dp, 50)],
                             recs, gencc, f"d27_{i}")
            for kw in ({"gene": "HFE"}, {"acmg_only": True}, {}):
                out = call(bad, **kw, **shut)
                self.assertIsInstance(out, clinical.ClinicalVariantsOut, (dp, kw))
                if kw:
                    self.assertEqual(out.model_dump_json(),
                                     call(clean, **kw, **shut).model_dump_json(), (dp, kw))
            opened = call(bad, include_sensitive=True)
            f = next(x for x in opened.findings if x.clinvar.variation_id == 55102)
            self.assertIsNone(f.call.dp, dp)          # coerced to unknown, not an error
            self.assertEqual(f.call.gq, 50)
            self.assertFalse(f.call.low_confidence)
        # SQLite can also retain a BLOB in a TEXT column. Decoding the filter
        # while matching would let a hidden malformed value break a visible query.
        blob = self.world([hfe_row, ("chr17", 41245000, None, "C", "T", "0/1",
                                    30, 50, b"\xff")], recs, gencc, "d27_blob")
        self.assertEqual(call(blob, gene="HFE", **shut).model_dump_json(),
                         call(clean, gene="HFE", **shut).model_dump_json())
        # the same coercion on a visible row, and through the registered tool
        w = self.world([("chr6", 26093141, None, "G", "A", "1/1", "abc", None)], recs,
                       gencc, "d27_vis")
        with use(w):
            structured = run(mcp.call_tool("clinical_variants", {"gene": "HFE"}))[1]
        self.assertEqual(structured["result"]["findings"][0]["call"],
                         {"dp": None, "gq": None, "filter": "PASS",
                          "low_confidence": False})

    def test_no_call_quality_is_built_for_a_row_behind_the_gate(self):
        """Why: D27's other half. Coercion fixes today's malformed values, but any future
        field that a row can break must not be read at all for a hidden finding, so no
        row behind the gate can decide whether the tool answers. **Gate closed,
        explicitly**: a row is behind the gate only when the caller closed it."""
        hfe = rec(6, 26093141, 9, "G", "A", gene="HFE:3077", **_dz("0021001"))
        brca = rec(17, 41245000, 55102, "C", "T", gene="BRCA1:672", **_dz("0011450"))
        w = self.world([("chr6", 26093141, None, "G", "A", "1/1"),
                        ("chr17", 41245000, None, "C", "T", "0/1")], [hfe, brca],
                       [_ar("HFE", "MONDO:0021001")], "d27_spy")
        built, real = [], clinical.CallQuality

        def spy(**kw):
            built.append(kw)
            return real(**kw)
        with mock.patch.object(clinical, "CallQuality", spy):
            out = call(w, include_sensitive=False)
            self.assertEqual(out.held_back.sensitive_genes, 1)
            self.assertEqual(len(built), 1)        # the HFE finding only
            built.clear()
            call(w, include_sensitive=True)
            self.assertEqual(len(built), 2)
            built.clear()
            call(w)                                # the default: both, as above
            self.assertEqual(len(built), 2)


def mask_condition_names(out):
    """The serialised response with every condition name -- and the ids that resolve
    straight back to it -- blanked at both of D26's output points, and the D28 flag
    normalised. What is left is everything the narrow opt-in must NOT change: the genes
    (including `inheritance[].gene`), the counts, the notes, the call strings, the
    interpretation and the caveats. Blanked, not dropped, so nothing escapes the scan.
    The flag's own two echoes -- `filters` and the call strings that carry it forward --
    are normalised away here and asserted on their own."""
    d = out.model_dump()
    d["filters"]["show_withheld_condition_names"] = False
    for f in d["findings"]:
        for c in f["conditions"]:
            c["name"], c["mondo"], c["medgen"] = "", None, None
        for e in f["inheritance"]:
            e["condition"] = None
    return _D28_ECHO.sub("", json.dumps(d))


_D28_ECHO = re.compile(r", show_withheld_condition_names=True"
                       r"|show_withheld_condition_names=True, "
                       # since 2026-12-13 min_stars=1 is the default and is dropped from
                       # call strings, so the flag can be the only argument left
                       r"|show_withheld_condition_names=True")


_LONG_NAME = ("BRCA2-related hereditary predisposition to breast, ovarian, pancreatic "
              "and prostate cancer with early onset, multiple primary tumours and a "
              "family history spanning at least three first-degree relatives, syndrome "
              "number {i} of the long-name worst case measured here")


class NarrowConditionNameOptInTests(_World):
    """D28: reading one withheld condition name must not cost the whole sensitive gate --
    and must not buy anything else either. The gate keys on the record's own genes and
    goes on doing exactly that; only D26's redaction gets a second way out.

    D29 made the gate a choice rather than a default, which makes this parameter
    reachable-as-meaningful **only on a call that also passes `include_sensitive=False`**
    (with the gate open there is nothing redacted for it to unredact). Every call in this
    class therefore closes the gate explicitly, and the point of the class is that the
    narrow opt-in still works exactly as specified there."""

    # findings the gate hides because their OWN gene is sensitive: a 2-star BRCA1 record
    # and a 1-star GBA1 one (so both held-back buckets are in play).
    GATED = [rec(17, 41245000, 55102, "C", "T", gene="BRCA1:672",
                 cond="Hereditary_breast_ovarian_cancer_syndrome",
                 disdb="MONDO:MONDO:0011450,MedGen:C0677776"),
             rec(1, 155205000, 4290, "G", "A", gene="GBA1:2629", stars=1,
                 **_dz("0009265"))]
    GATED_ROWS = [("chr17", 41245000, None, "C", "T", "0/1"),
                  ("chr1", 155205000, None, "G", "A", "0/1")]
    # the D26 repro records, unchanged, are the visible half of both worlds
    VISIBLE = SensitiveConditionNameTests.RECORDS
    VISIBLE_ROWS = SensitiveConditionNameTests.ROWS
    GENCC = SensitiveConditionNameTests.GENCC

    _pair = None

    def worlds(self):
        """(with the gated findings, without them). Same catalog records in both, so only
        the genome rows differ -- the D14/D18 comparison the gate has to survive."""
        if NarrowConditionNameOptInTests._pair is None:
            recs = self.VISIBLE + self.GATED
            NarrowConditionNameOptInTests._pair = (
                self.world(self.VISIBLE_ROWS + self.GATED_ROWS, recs, self.GENCC, "d28a"),
                self.world(self.VISIBLE_ROWS, recs, self.GENCC, "d28b"))
        return NarrowConditionNameOptInTests._pair

    def test_the_phrase_names_the_narrow_option_and_not_the_gate(self):
        """Why: D28's defect. A phrase that answers "why can't I see this name?" with
        include_sensitive=True sends a reader who wanted one word through the one gate
        the product asks them to think about. The phrase must name the narrow option."""
        self.assertEqual(clinical._CONDITION_WITHHELD, D26_PHRASE)
        self.assertNotIn("include_sensitive", clinical._CONDITION_WITHHELD)
        self.assertIn("show_withheld_condition_names=True", clinical._CONDITION_WITHHELD)

    def test_the_option_unredacts_every_output_path_and_nothing_else(self):
        """Why: D26 redacts at two places -- `conditions[].name` (with its ids) and
        `inheritance[].condition`. A path that stayed redacted would make the opt-in a
        half-measure; anything else that changed would make it a second gate."""
        w, _ = self.worlds()
        out = call(w, min_stars=1, limit=25, include_sensitive=False,
                   show_withheld_condition_names=True)
        self.assertNotIn(D26_PHRASE, out.model_dump_json())
        linc = one(out, "LINC00373")
        self.assertEqual([c.model_dump() for c in linc.conditions],
                         [{"name": "BRCA2-related cancer predisposition",
                           "mondo": "MONDO:0700269", "medgen": "MedGen:CN377758"}])
        spg11 = one(out, "SPG11")
        self.assertEqual([c.name for c in spg11.conditions],
                         ["Hereditary spastic paraplegia 11",
                          "Cerebral amyloid angiopathy, APP-related",
                          "SPG11-related disorder"])
        self.assertIn("Cerebral amyloid angiopathy, APP-related",      # the second path
                      [e.condition for e in spg11.inheritance])
        self.assertTrue(out.filters.show_withheld_condition_names)
        # and the rest of the response is the gate-closed response, byte for byte
        plain = call(w, min_stars=1, limit=25, include_sensitive=False)
        self.assertEqual(mask_condition_names(out), mask_condition_names(plain))

    def test_without_the_option_every_path_stays_redacted(self):
        """Why: the other direction. With the gate closed the redaction is on and nothing
        may undo it unasked -- not the conditions list, not the inheritance list."""
        w, _ = self.worlds()
        for kw in ({}, {"show_withheld_condition_names": False}):
            out = call(w, min_stars=1, limit=25, include_sensitive=False, **kw)
            self.assertEqual([c.name for c in one(out, "LINC00373").conditions],
                             [D26_PHRASE], kw)
            spg11 = one(out, "SPG11")
            self.assertEqual([c.name for c in spg11.conditions][1], D26_PHRASE, kw)
            self.assertIn(D26_PHRASE, [e.condition for e in spg11.inheritance], kw)
            text = out.model_dump_json()
            self.assertNotIn("BRCA2-related cancer predisposition", text)
            self.assertNotIn("Cerebral amyloid angiopathy", text)
            self.assertIsNone(_SENS_RE.search(text), kw)

    def test_the_option_reveals_no_finding_in_a_gated_gene(self):
        """Why: this is the whole of the new power, and its whole limit. With the gate
        still closed, a BRCA1 and a GBA1 finding must stay hidden, uncounted where D18
        says so, and absent from every field; the only place a sensitive symbol may
        appear is a condition name the caller asked to read."""
        w, without = self.worlds()
        narrow = {"include_sensitive": False, "show_withheld_condition_names": True}
        out = call(w, min_stars=1, limit=25, **narrow)
        plain = call(w, min_stars=1, limit=25, include_sensitive=False)
        self.assertEqual([f.id for f in out.findings], [f.id for f in plain.findings])
        for f in out.findings:
            for x in f.genes:
                self.assertNotIn(x.symbol.upper(), SENSITIVE_GENES, f.id)
            self.assertEqual(f.same_gene_partners, [])
        # the hidden findings are still hidden, and still counted exactly as before
        self.assertEqual((out.held_back.sensitive_genes, out.held_back.below_min_stars),
                         (plain.held_back.sensitive_genes, plain.held_back.below_min_stars))
        self.assertEqual(out.held_back.sensitive_genes, 2)
        # everything except the names the caller asked for carries no sensitive symbol
        self.assertIsNone(_SENS_RE.search(mask_condition_names(out)))
        # a filtered query stays identical whether or not the person has the hidden
        # finding (D18), with the narrow option on
        for kw in ({"gene": "LINC00373", "min_stars": 1}, {"gene": "SPG11"},
                   {"acmg_only": True}, {"gene": "BRCA1"}, {"gene": "gba1"},
                   {"gene": "NALF1", "min_stars": 1, "limit": 1}):
            x, y = call(w, **kw, **narrow), call(without, **kw, **narrow)
            self.assertEqual(x.model_dump_json(), y.model_dump_json(), kw)
        # D14: the direct query for a gated gene answers with the fixed note only
        direct = call(w, gene="BRCA1", **narrow)
        self.assertEqual((direct.findings, direct.total_matches), ([], 0))
        self.assertIn(clinical.SENSITIVE_GENE_QUERY_NOTE, direct.notes)
        self.assertEqual(direct.model_dump_json(),
                         call(without, gene="BRCA1", **narrow).model_dump_json())

    def test_the_gate_still_unredacts_on_its_own(self):
        """Why: D28 adds a way out, it does not move one. `include_sensitive=True` must
        keep showing the names it shows today, which makes the narrow option redundant
        once the gate is open -- the two are not exclusive."""
        w, _ = self.worlds()
        open_gate = call(w, min_stars=1, limit=25, include_sensitive=True)
        both = call(w, min_stars=1, limit=25, include_sensitive=True,
                    show_withheld_condition_names=True)
        self.assertNotIn(D26_PHRASE, open_gate.model_dump_json())
        self.assertEqual(mask_condition_names(open_gate), mask_condition_names(both))
        self.assertEqual([[c.name for c in f.conditions] for f in open_gate.findings],
                         [[c.name for c in f.conditions] for f in both.findings])
        self.assertTrue(by_gene(open_gate, "BRCA1"))        # the gate, unchanged
        # and the open gate is the default, so the plain call unredacts too
        self.assertEqual(call(w, min_stars=1, limit=25).model_dump_json(),
                         open_gate.model_dump_json())

    def test_the_option_is_echoed_in_the_calls_the_response_offers(self):
        """Why: a caller who follows `next` or a held-back call must land on the same
        view, not back behind the redaction; and a caller who never asked must never be
        shown the parameter in a call string. Both halves of the gate-closed caller's
        own choice travel with it, and the call that opens the gate drops only the gate
        (D29: opening it means dropping `include_sensitive=False`, not adding a `True`)."""
        w, _ = self.worlds()
        shut = {"include_sensitive": False}
        # min_stars=2: at the floor (the default since 2026-12-13) nothing is held back
        # by stars at all, so there would be no below_min_stars_call to echo the option in
        out = call(w, min_stars=2, show_withheld_condition_names=True, **shut)
        self.assertEqual(out.held_back.below_min_stars_call,
                         "clinical_variants(include_sensitive=False, "
                         "show_withheld_condition_names=True)")
        self.assertEqual(out.held_back.sensitive_genes_call,
                         "clinical_variants(min_stars=2, "
                         "show_withheld_condition_names=True)")
        paged = call(w, min_stars=1, limit=2, show_withheld_condition_names=True, **shut)
        self.assertIn("clinical_variants(include_sensitive=False, "
                      "show_withheld_condition_names=True, limit=2, offset=2, continuation=",
                      paged.next[-1])
        rest = call(w, **next_args(paged))
        self.assertNotIn(D26_PHRASE, rest.model_dump_json())
        plain = call(w, min_stars=1, limit=2, **shut)
        for s in plain.next + [plain.held_back.below_min_stars_call or "",
                               plain.held_back.sensitive_genes_call or ""]:
            self.assertNotIn("show_withheld_condition_names", s)

    def test_the_unredacted_worst_case_still_fits_the_response_budget(self):
        """Why: unredacting swaps a fixed 120-char phrase for real condition names, which
        can be much longer, so the page can only grow. Measured, not reasoned about: a
        full page of long withheld names must still come back as a response within
        `config.max_response_chars()` -- shed and marked if it has to be, never a
        response_too_large where the redacted call answered.

        The cap is pinned at 50,000 -- the figure this fixture's 26 long-named findings
        were sized against. The default rose to 100,000 on 2026-12-13, at which the whole
        page fits and nothing sheds, so against the default the shed and paging
        assertions below would stop measuring anything. The default's own value is pinned
        by test_steering_text."""
        recs, rows = [], []
        for i in range(26):
            names = "|".join(_LONG_NAME.format(i=f"{i}.{j}").replace(" ", "_")
                             for j in range(8))
            recs.append(rec(7, 100000 + i, 7000 + i, "G", "A", gene=f"NOTGATED{i}:{900 + i}",
                            cond=names, disdb="|".join(["."] * 8)))
            rows.append(("chr7", 100000 + i, None, "G", "A", "0/1"))
        w = self.world(rows, recs, [], "d28_long")
        # the gate is closed on both calls, because that is where the redaction this
        # measures exists at all (D29); the open-gate worst case is the test below
        env = mock.patch.dict(os.environ, {"GENOSCOPE_MAX_RESPONSE_CHARS": "50000"})
        with env:
            plain = call(w, limit=25, include_sensitive=False)
            out = call(w, limit=25, include_sensitive=False,
                       show_withheld_condition_names=True)
            with use(w):
                cap = config.max_response_chars()
        self.assertEqual(cap, 50_000)
        self.assertIsInstance(out, clinical.ClinicalVariantsOut)
        self.assertLessEqual(len(out.model_dump_json()), cap)
        self.assertGreater(out.returned, 0)          # no single finding overflows alone
        self.assertEqual(out.returned, len(out.findings))
        # the growth is real (so this measures something) and the cap absorbed it
        self.assertGreater(len(_LONG_NAME), len(clinical._CONDITION_WITHHELD))
        self.assertGreater(plain.returned, out.returned)
        self.assertTrue(out.truncated)
        self.assertIn(f"offset={out.returned}", out.truncation)
        with env:
            rest = call(w, **next_args(out))
        self.assertLessEqual(len(rest.model_dump_json()), cap)
        self.assertEqual(len({f.id for f in out.findings + rest.findings}),
                         out.returned + rest.returned)

    def test_the_open_default_worst_case_still_fits_the_response_budget(self):
        """Why: D29 makes the ordinary response bigger, because findings the old default
        withheld are now in it. The worst case is the same shape as the one above -- 26
        findings, eight long condition names each -- but with every finding in a gated
        gene, so the whole page is what the old default would have reduced to a single
        number. Measured against `config.max_response_chars()`, not reasoned about: the
        ordinary call must come back as a `ClinicalVariantsOut` within the budget, shed
        and marked by `Capped.cap` if it has to be, never a `response_too_large` where
        the gate-closed call answered."""
        gated = sorted(SENSITIVE_GENES)
        recs, rows = [], []
        for i in range(26):
            names = "|".join(_LONG_NAME.format(i=f"{i}.{j}").replace(" ", "_")
                             for j in range(8))
            sym = gated[i % len(gated)]
            recs.append(rec(7, 200000 + i, 8000 + i, "G", "A", gene=f"{sym}:{900 + i}",
                            cond=names, disdb="|".join(["."] * 8)))
            rows.append(("chr7", 200000 + i, None, "G", "A", "0/1"))
        w = self.world(rows, recs, [], "d29_long")
        with use(w):
            cap = config.max_response_chars()
        self.assertEqual(cap, 100_000)
        out = call(w, limit=25)                         # the default: gate open
        self.assertIsInstance(out, clinical.ClinicalVariantsOut)
        self.assertLessEqual(len(out.model_dump_json()), cap)
        self.assertGreater(out.returned, 0)          # no single finding overflows alone
        self.assertEqual(out.returned, len(out.findings))
        self.assertEqual(out.held_back.sensitive_genes, 0)
        # every finding shown is in a gated gene, so this page is exactly what the
        # withdrawn default turned into a count
        for f in out.findings:
            self.assertTrue(any(x.symbol.upper() in SENSITIVE_GENES for x in f.genes),
                            f.id)
        # paging reaches the rest, and each page fits too
        seen, kw = [], {"limit": 25}
        while kw:
            page = call(w, **kw)
            self.assertLessEqual(len(page.model_dump_json()), cap)
            seen += [f.id for f in page.findings]
            kw = next_args(page) if page.more_results else {}
        self.assertEqual(len(set(seen)), 26)
        # and the same world with the gate closed shows nothing at all, which is the
        # size difference the flip buys
        shut = call(w, limit=25, include_sensitive=False)
        self.assertEqual((shut.total_matches, shut.held_back.sensitive_genes), (0, 26))
        self.assertLess(len(shut.model_dump_json()), len(out.model_dump_json()))


class GenccRealTitleTests(_Tmp):
    def test_titles_seen_in_the_real_export_are_mapped(self):
        """Why: the real GenCC export (run 2026-12-06) writes 'Y-linked inheritance' and
        'Digenic inheritance'; the first real build stopped on them (fail loud). They
        must map to YL / DG rather than stop every future build."""
        vcf, tsv, out = (os.path.join(self.tmp, n) for n in ("v.vcf.gz", "g.tsv", "c.db"))
        make_vcf(vcf, [rec(1, 100, 1, "G", "A", gene="RECA:1"),
                       rec("Y", 3000000, 2, "G", "A", gene="RECY:2")])
        make_gencc(tsv, [g("RECA", "Digenic inheritance"), g("RECY", "Y-linked inheritance")])
        build_clinvar.build_catalog(vcf, tsv, out, log=lambda *a: None)
        self.assertEqual(catalog_rows(out, "SELECT gene, moi FROM gencc ORDER BY gene"),
                         [("RECA", "DG"), ("RECY", "YL")])


class ClaimGradeTests(_World):
    """claim-evidence spec section 10 / D4. The finding's own grade comes from ClinVar's
    review status, not from how many papers cite it: a `discover` grade is a proxy built
    from paper types, and reusing it here would understate an expert-panel claim and
    overstate a single-submitter one."""

    def test_the_star_to_grade_table(self):
        for stars, grade in ((4, "A"), (3, "A"), (2, "B"), (1, "C")):
            g, basis = clinical._claim_grade(stars, "a status", 0)
            self.assertEqual(g, grade, stars)
            self.assertEqual(basis, "claim-level: ClinVar review status 'a status' "
                                    f"({stars} star(s))")

    def test_low_penetrance_caps_at_b_and_says_so(self):
        """A low-penetrance record says the variant often does not cause the condition;
        that is a weaker claim about THIS person whatever the review status, so an
        expert-panel record is capped rather than reported at A."""
        for stars in (3, 4):
            g, basis = clinical._claim_grade(stars, "a status", 1)
            self.assertEqual(g, "B", stars)
            self.assertTrue(basis.endswith("; capped at B: low penetrance"), basis)

    def test_the_cap_does_not_raise_a_lower_grade(self):
        """claim-evidence D30: and the "capped at B" clause is appended ONLY when the cap
        fired. A 2-star low-penetrance record that reads "capped at B" invites the reader
        to think the claim was stronger than it was; the record is still marked low
        penetrance, which is the part that matters."""
        for stars, grade in ((2, "B"), (1, "C")):
            g, basis = clinical._claim_grade(stars, "a status", 1)
            self.assertEqual(g, grade, stars)
            self.assertTrue(basis.endswith("; low penetrance"), basis)
            self.assertNotIn("capped at B", basis)

    def test_a_zero_star_record_would_fail_loud(self):
        """0-star records are stored but never reported (min_stars is 1-4). If one ever
        reached `_render`, a silent default grade would be a guess about an unreviewed
        claim."""
        with self.assertRaises(KeyError):
            clinical._claim_grade(0, "no_assertion_criteria_provided", 0)

    def test_the_grade_reaches_the_tool_output(self):
        out = call(self.W, min_stars=1, limit=25)
        got = {f.id: (f.stars, f.grade, f.basis, f.review_status, f.low_penetrance)
               for f in out.findings}
        self.assertTrue(got)
        for fid, (stars, grade, basis, status, low) in got.items():
            table = {4: "A", 3: "A", 2: "B", 1: "C"}[stars]
            self.assertEqual(grade, "B" if (low and table == "A") else table, fid)
            # the status quoted is the finding's OWN `review_status`, so the two can
            # never drift apart in the response the person reads
            self.assertTrue(basis.startswith(f"claim-level: ClinVar review status "
                                             f"'{status}' ({stars} star(s))"), fid)
        self.assertEqual({v[1] for v in got.values()}, {"A", "B", "C"})

    def test_the_hfe_low_penetrance_finding_is_capped_end_to_end(self):
        f = one(call(self.W), "HFE")
        # 2 stars is already B, so nothing is capped: the clause says what is true.
        self.assertEqual((f.stars, f.low_penetrance, f.grade), (2, True, "B"))
        self.assertEqual(f.basis, "claim-level: ClinVar review status "
                                  f"'{f.review_status}' (2 star(s)); low penetrance")

    def test_only_two_fields_were_added_and_nothing_was_reordered(self):
        """The rest of the response must be byte-identical to the pre-change output for
        the same fixture: this stream adds evidence wording, it does not re-rank or
        re-word clinical findings. The field list below is the pre-change one with
        `grade` and `basis` inserted; `_sort_key` reads neither."""
        self.assertEqual(tuple(ClinicalFinding.model_fields), (
            "id", "chrom", "pos", "ref", "alt", "rsid", "genes", "conditions",
            "significance", "low_penetrance", "other_terms", "stars", "review_status",
            "review_status_plain", "molecular_consequence", "zygosity", "gt", "call",
            "clinvar", "inheritance", "interpretation", "interpretation_text",
            "grade", "basis", "acmg_reportable", "same_gene_partners", "caveats",
            "caveat_text", "next"))
        out = call(self.W, min_stars=1, limit=25)
        order = [f.id for f in out.findings]
        with mock.patch.object(clinical, "_claim_grade",
                               return_value=("A", "claim-level: x")):
            flat = call(self.W, min_stars=1, limit=25)
        self.assertEqual([f.id for f in flat.findings], order)
        self.assertEqual(
            [f.model_dump(exclude={"grade", "basis"}) for f in flat.findings],
            [f.model_dump(exclude={"grade", "basis"}) for f in out.findings])

    def test_the_docstring_says_the_grade_is_not_discovers(self):
        d = " ".join(clinical_variants.__doc__.split())
        self.assertIn("Each finding's `grade`/`basis` rest on ClinVar's review status, "
                      "not on discover's grades.", d)
        self.assertLess(len(d), 2000)
