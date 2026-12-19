"""Hermetic tests for the api-upgrades stream: polygenic_scores best_per_trait and
`validation` (PGS Catalog performance metadata), list_vocabulary, and `call` on
query_findings. Stdlib only (unittest)."""

from __future__ import annotations

import os

# Isolate every module from a real data/prs_performance.db. `unittest discover -s tests`
# skips tests/__init__.py, so this module's import is what forces it; it is never popped.
_NO_PERF = "/nonexistent-prs-perf/prs_performance.db"
os.environ["PRS_PERF_DB"] = _NO_PERF

import contextlib
import csv
import io
import shutil
import sqlite3
import tempfile
import unittest

import asyncio

import build_prs_performance as bpp
from tests.interface_contract import next_args
from mcp_server import config

import json

import build_prs_precomputed

try:
    from test_discover import _ENV_KEYS, _spec, build_world, budget, use
    budget_ctx = budget
    from test_summary_hooks import _exec_hook
except ImportError:  # pragma: no cover: `python -m unittest tests.test_api_upgrades`
    from tests.test_discover import _ENV_KEYS, _spec, build_world, budget, use
    budget_ctx = budget
    from tests.test_summary_hooks import _exec_hook


def run(coro):
    return asyncio.run(coro)

_MCOLS = [bpp._M[k] for k in ("ppm", "score", "pss", "pgp", "pmid", "hr", "or", "beta",
                              "auroc", "cindex", "other")]
_SCOLS = ["PGS Sample Set (PSS)", "Polygenic Score (PGS) ID", "Number of Individuals",
          "Number of Cases", "Broad Ancestry Category"]
_PCOLS = ["Polygenic Score (PGS) ID", "PGS Publication (PGP) ID", "Type of Variant Weight"]


def _write_csv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        w.writerows(rows)


def _read_bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def _m(ppm, score, pss, pgp, hr="", or_="", beta="", auroc="", cidx="", other="", pmid="1"):
    return [ppm, score, pss, pgp, pmid, hr, or_, beta, auroc, cidx, other]


def write_catalog_csvs(d, metrics, samples, scores):
    """Write the three PGS Catalog CSVs (only the columns the builder reads)."""
    paths = {k: os.path.join(d, v) for k, v in bpp.FILES.items()}
    _write_csv(paths["metrics"], _MCOLS, metrics)
    _write_csv(paths["samples"], _SCOLS, samples)
    _write_csv(paths["scores"], _PCOLS, scores)
    return paths


def build_perf(d, metrics, samples, scores, name="perf.db"):
    """Run the real builder on tiny CSVs; returns the output path."""
    paths = write_catalog_csvs(d, metrics, samples, scores)
    out = os.path.join(d, name)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = bpp.main(["--metrics", paths["metrics"], "--samples", paths["samples"],
                       "--scores", paths["scores"], "--out", out])
    assert rc == 0, rc
    return out


class ConfigTests(unittest.TestCase):
    def test_perf_path_honours_env_and_default(self):
        """The performance file is a separate catalog with its own env override (D1), so a
        deployment can place it independently of prs.db."""
        self.assertEqual(config.prs_performance_db_path(), _NO_PERF)
        old = os.environ.pop("PRS_PERF_DB")
        try:
            self.assertTrue(config.prs_performance_db_path().endswith(
                os.path.join("data", "prs_performance.db")))
        finally:
            os.environ["PRS_PERF_DB"] = old


class BuilderTests(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.d, ignore_errors=True)

    def _rows(self, out, sql="SELECT * FROM prs_performance ORDER BY ppm_id"):
        c = sqlite3.connect(out)
        c.row_factory = sqlite3.Row
        try:
            return [dict(r) for r in c.execute(sql)]
        finally:
            c.close()

    def _build(self, metrics, samples=None, scores=None):
        samples = samples if samples is not None else [
            ["PSS1", "PGS1", "1000", "", "European"]]
        scores = scores if scores is not None else [["PGS1", "PGP1", "Beta"]]
        return build_perf(self.d, metrics, samples, scores)

    def test_ancestry_split_protects_comma_category_and_maps_conservatively(self):
        """The Middle Eastern category contains commas; splitting it would invent
        categories. Only unambiguous categories map to a superpopulation (D6), so a person
        is never told a score was evaluated in their ancestry on an ambiguous label."""
        gme = bpp._GME
        self.assertEqual(bpp.split_ancestry(f"European, {gme}, East Asian"),
                         ["European", gme, "East Asian"])
        self.assertEqual(bpp.split_ancestry(gme), [gme])
        self.assertEqual(bpp.split_ancestry(""), [])
        self.assertEqual(bpp.superpop_of(["African American or Afro-Caribbean", "Sub-Saharan African"]), "AFR")
        self.assertEqual(bpp.superpop_of(["Hispanic or Latin American"]), "AMR")
        for cats in ([gme], ["European", "East Asian"], ["European", "Other"],
                     ["South East Asian"], ["Not reported"], []):
            self.assertIsNone(bpp.superpop_of(cats), cats)

    def test_comma_category_kept_whole_in_output(self):
        """End to end, the stored verbatim ancestry keeps the comma category as one piece
        and the row gets a NULL superpop."""
        out = self._build([_m("PPM1", "PGS1", "PSS1", "PGP1", auroc="0.7")],
                          samples=[["PSS1", "PGS1", "10", "", f"{bpp._GME}, European"]])
        r = self._rows(out)[0]
        self.assertEqual(r["ancestry"], f"{bpp._GME}|European")
        self.assertIsNone(r["superpop"])

    def test_pss_aggregation_sums_individuals_and_unions_categories(self):
        """A sample set spanning several rows (one per cohort) must count every
        individual once and keep every ancestry, or the headline N and the ancestry list
        would understate the evaluation. Case counts are not stored."""
        out = self._build(
            [_m("PPM1", "PGS1", "PSS1", "PGP1", auroc="0.7")],
            samples=[["PSS1", "PGS1", "2221.0", "5.0", "European"],
                     ["PSS1", "PGS1", "1000", "", "European, East Asian"],
                     ["PSS1", "PGS1", "", "", "European"]])
        r = self._rows(out)[0]
        self.assertEqual(r["n_individuals"], 3221)
        self.assertEqual(r["ancestry"], "European|East Asian")
        self.assertIsNone(r["superpop"])
        self.assertNotIn("n_cases", r)

    def test_external_derivation(self):
        """`external` claims independence, so it is 1 only when both publications are known
        and differ; a missing id must not manufacture an independent evaluation."""
        out = self._build(
            [_m("PPM1", "PGS1", "PSS1", "PGP1", auroc="0.7"),
             _m("PPM2", "PGS1", "PSS1", "PGP2", auroc="0.7"),
             _m("PPM3", "PGS1", "PSS1", "", auroc="0.7"),
             _m("PPM4", "PGS9", "PSS1", "PGP2", auroc="0.7")],
            scores=[["PGS1", "PGP1", "Beta"], ["PGS9", "", "Beta"]])
        self.assertEqual({r["ppm_id"]: r["external"] for r in self._rows(out)},
                         {"PPM1": 0, "PPM2": 1, "PPM3": 0, "PPM4": 0})

    def test_metric_families_and_order(self):
        """The headline metric label is stored verbatim and chosen in a fixed order, so
        clients see what was measured; no unit is invented and a row without a parsable
        metric is still an evaluation."""
        rows = [
            _m("PPM1", "PGS1", "PSS1", "PGP1", or_="1.5 [1.2,1.8]", auroc="0.62 [0.6,0.64]",
               other="R² = 0.1"),
            _m("PPM2", "PGS1", "PSS1", "PGP1", cidx="0.7 (0.01)", or_="1.5", other="R² = 0.1"),
            _m("PPM3", "PGS1", "PSS1", "PGP1", other="R² = 0.1 [0.05, 0.15]", or_="1.5"),
            _m("PPM4", "PGS1", "PSS1", "PGP1", or_="1.5 [1.2,1.8]", hr="2", beta="3"),
            _m("PPM5", "PGS1", "PSS1", "PGP1", hr="2.5 (0.1)", beta="3"),
            _m("PPM6", "PGS1", "PSS1", "PGP1", beta="28.01 (0.18)"),
            _m("PPM7", "PGS1", "PSS1", "PGP1"),
        ]
        by = {r["ppm_id"]: r for r in self._rows(self._build(rows))}
        self.assertEqual((by["PPM1"]["metric"], by["PPM1"]["estimate"], by["PPM1"]["ci_lower"],
                          by["PPM1"]["ci_upper"]), ("AUROC", 0.62, 0.6, 0.64))
        self.assertEqual((by["PPM2"]["metric"], by["PPM2"]["ci_lower"]), ("C-index", None))
        self.assertEqual((by["PPM3"]["metric"], by["PPM3"]["ci_lower"], by["PPM3"]["ci_upper"]),
                         ("R²", 0.05, 0.15))
        self.assertEqual(by["PPM4"]["metric"], "OR")
        self.assertEqual(by["PPM5"]["metric"], "HR")
        self.assertEqual((by["PPM5"]["ci_lower"], by["PPM5"]["ci_upper"]), (None, None))
        self.assertEqual((by["PPM6"]["metric"], by["PPM6"]["estimate"]), ("Beta", 28.01))
        self.assertIsNone(by["PPM7"]["metric"])
        self.assertEqual(len(by), 7)

    def test_r2_predicate(self):
        """R2-type means the name contains R2/R² not preceded by a letter. A correlation is
        not an R2, and a *100 percentage keeps its label and printed number unrescaled."""
        for name in ("R²", "partial-R2", "partial R²", "Incremental R2 (full model vs. covariates alone)",
                     "Nagelkerke's Pseudo-R²", "Variance explained (Nagelkerke's R2*100)",
                     "Nagelkerke's R2*100"):
            self.assertTrue(bpp._R2_RE.search(name), name)
        self.assertFalse(bpp._R2_RE.search("Partial Correlation (partial-r)"))
        self.assertFalse(bpp._R2_RE.search("AR2 something"))
        h = bpp.headline_metric({bpp._M["other"]: "Nagelkerke's R2*100 = 4.5"})
        self.assertEqual(h, ("Nagelkerke's R2*100", 4.5, None, None))
        # rejected: falls through to OR, or to NULL
        h = bpp.headline_metric({bpp._M["other"]: "Partial Correlation (partial-r) = 0.05",
                                 bpp._M["or"]: "1.3"})
        self.assertEqual(h[0], "OR")
        h = bpp.headline_metric({bpp._M["other"]: "Partial Correlation (partial-r) = 0.05"})
        self.assertEqual(h, (None, None, None, None))

    def test_other_metrics_parsing(self):
        """Names can contain commas, `est [lo, hi]` is an interval and `est (se)` is not;
        mis-reading an SE as a CI would show false precision."""
        got = bpp.parse_other("Odds Ratio (OR, top 20% vs bottom 20%) = 2.1 [1.5, 2.9], "
                              "R² = 0.12 (0.01), PGS R2 (no covariates) = 4e-05")
        self.assertEqual(got, [("Odds Ratio (OR, top 20% vs bottom 20%)", 2.1, 1.5, 2.9),
                               ("R²", 0.12, None, None),
                               ("PGS R2 (no covariates)", 4e-05, None, None)])
        self.assertEqual(bpp.parse_other("Spearman's ρ = NA, R² = 0.3"),
                         [("R²", 0.3, None, None)])
        got = bpp.parse_other("Hazard ratio (HR, >=3 vs <0.5 risk) = 3.02 [2.73,3.33], "
                              "Incremental variance for WHIIRS>=10 = 0.27, Odds ratio (OR, <= 80) = 1.5")
        self.assertEqual([(g[0], g[1]) for g in got],
                         [("Hazard ratio (HR, >=3 vs <0.5 risk)", 3.02),
                          ("Incremental variance for WHIIRS>=10", 0.27),
                          ("Odds ratio (OR, <= 80)", 1.5)])
        self.assertEqual(bpp.parse_standard("1.55 [1.52,1.58]"), (1.55, 1.52, 1.58))
        self.assertEqual(bpp.parse_standard("28.01 (0.18)"), (28.01, None, None))
        self.assertIsNone(bpp.parse_standard("n/a"))

    def test_exit_codes_and_failed_run_keeps_existing_output(self):
        """Exit 2 for usage errors, 1 for malformed input, and a failed run must leave the
        previous catalog byte-identical (temp file then os.replace)."""
        out = self._build([_m("PPM1", "PGS1", "PSS1", "PGP1", auroc="0.7")])
        before = _read_bytes(out)
        paths = {k: os.path.join(self.d, v) for k, v in bpp.FILES.items()}
        err = io.StringIO()
        with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(bpp.main(["--src-dir", os.path.join(self.d, "nope"),
                                       "--out", out]), 2)
            self.assertEqual(bpp.main(["--out", out]), 2)
            with self.assertRaises(SystemExit) as cm:
                bpp.main(["--bogus"])
            self.assertEqual(cm.exception.code, 2)
            _write_csv(paths["metrics"], ["wrong", "header"], [["a", "b"]])
            rc = bpp.main(["--src-dir", self.d, "--out", out])
        self.assertEqual(rc, 1)
        self.assertIn("missing column", err.getvalue())
        self.assertEqual(_read_bytes(out), before)
        self.assertEqual([f for f in os.listdir(self.d) if f.endswith(".tmp")], [])

    def test_idempotent_rerun_prints_counts_and_leaves_prs_db_alone(self):
        """A rerun gives the same rows; the counts printed are what an operator compares
        with the Catalog; and prs.db is never touched (a write would change catalog_sig and
        invalidate every genome's precompute)."""
        prs = os.path.join(self.d, "prs.db")
        c = sqlite3.connect(prs); c.execute("CREATE TABLE t(x)"); c.commit(); c.close()
        os.utime(prs, (1_000_000, 1_000_000))
        st = os.stat(prs)
        metrics = [_m("PPM1", "PGS1", "PSS1", "PGP2", auroc="0.7"),
                   _m("PPM2", "PGS1", "PSS9", "PGP1")]
        paths = write_catalog_csvs(self.d, metrics, [["PSS1", "PGS1", "10", "", "European"]],
                                   [["PGS1", "PGP1", "Beta"]])
        out = os.path.join(self.d, "perf.db")
        prev_prs = os.environ.get("PRS_DB")
        os.environ["PRS_DB"] = prs          # the builder runs while this prs.db is "served"
        self.addCleanup(lambda: os.environ.pop("PRS_DB", None) if prev_prs is None
                        else os.environ.__setitem__("PRS_DB", prev_prs))
        argv = ["--metrics", paths["metrics"], "--samples", paths["samples"],
                "--scores", paths["scores"], "--out", out]
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self.assertEqual(bpp.main(argv), 0)
        first = self._rows(out)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(bpp.main(argv), 0)
        self.assertEqual(self._rows(out), first)
        text = buf.getvalue()
        self.assertIn("input rows: 2", text)
        self.assertIn("rows written: 2 (1 distinct scores, 1 external)", text)
        self.assertIn("rows with NULL metric: 1", text)
        self.assertIn("rows with NULL superpop: 1", text)
        self.assertIn("bytes", text)
        self.assertEqual(self._rows(out, "SELECT key FROM prs_performance_meta WHERE key LIKE '%sha256'").__len__(), 3)
        self.assertEqual(oct(os.stat(out).st_mode & 0o777), "0o644")   # readable by the app
        st2 = os.stat(prs)
        self.assertEqual((st.st_size, st.st_mtime), (st2.st_size, st2.st_mtime))


def build_topics_world(d, topics: dict, specs=None):
    """A world whose prs.db has prs_score_topics rows. test_discover's _build_prs never
    inserts topics, and a write to prs.db after the precompute would stale it (catalog_sig),
    so topics are inserted BEFORE the precompute runs."""
    specs = specs or [_spec(f"PGS{i:03d}", f"Trait {i}", f"EFO_{i}", 50) for i in range(1, 9)]
    paths = build_world(d, prs=specs, precompute=False)
    c = sqlite3.connect(paths["prs"])
    c.executemany("INSERT INTO prs_score_topics VALUES (?,?)",
                  [(sid, t) for t, sids in topics.items() for sid in sids])
    c.commit(); c.close()
    build_prs_precomputed.main(["--genome", paths["genome"], "--prs", paths["prs"]])
    return paths


_TOPICS = {"Cancer": ["PGS001", "PGS002", "PGS003"], "Metabolic disorder": ["PGS001", "PGS004"],
           "Cardiovascular disease": ["PGS005"], "Body measurement": ["PGS006"],
           "Neurological disorder": ["PGS007"], "Zeta topic": ["PGS008"]}


class VocabularyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_topics_world(os.path.join(cls.tmp, "w"), _TOPICS)
        cls.no_topics = build_world(os.path.join(cls.tmp, "n"), prs=[])
        c = sqlite3.connect(cls.no_topics["prs"]); c.execute("DROP TABLE prs_score_topics")
        c.commit(); c.close()
        c = sqlite3.connect(cls.paths["pubmed"])
        c.execute("CREATE TABLE mesh (pmid TEXT, descriptor TEXT, major INTEGER, ui TEXT)")
        c.executemany("INSERT INTO mesh VALUES (?,?,?,?)", [
            ("1", "Diabetes Mellitus", 1, "D003920"), ("2", "Diabetes Mellitus", 0, "D003920"),
            ("3", "Diabetes Mellitus", 0, "D003920"), ("1", "Myocardial Infarction", 1, "D009203"),
            ("2", "Myocardial Infarction", 1, "D009203"), ("3", "Obesity", 0, None)])
        c.commit(); c.close()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def lv(self, paths=None, **kw):
        from mcp_server.vocabulary import list_vocabulary
        with use(paths or self.paths):
            return run(list_vocabulary(**kw))

    def test_prs_topics_order_and_traits(self):
        """The tool must offer exactly the words polygenic_scores(topics=) accepts, most
        scores first (the resources' order), with the trait labels."""
        out = self.lv(kind="prs_topics")
        self.assertEqual(out.total_matches, 6)
        self.assertEqual([e.name for e in out.entries][:2], ["Cancer", "Metabolic disorder"])
        self.assertEqual(out.entries[0].score_count, 3)
        self.assertEqual(out.entries[0].traits, ["Trait 1", "Trait 2", "Trait 3"])
        self.assertIsNone(out.entries[0].ui)

    def test_mesh_entries(self):
        """MeSH entries carry the UI and document counts a model needs to pick a term."""
        out = self.lv(kind="mesh")
        self.assertEqual(out.total_matches, 3)
        e = out.entries[0]
        self.assertEqual((e.name, e.ui, e.n, e.major_n), ("Diabetes Mellitus", "D003920", 3, 1))
        self.assertIsNone(out.entries[2].ui)
        self.assertIsNone(e.score_count)
        ns = [x.n for x in out.entries]
        self.assertEqual(ns, sorted(ns, reverse=True))

    def test_paging_and_clamping(self):
        """Paging runs on the full filtered list; limit/offset are clamped, and an offset
        past the end is an empty page that keeps the true total."""
        full = self.lv(kind="prs_topics", limit=200)
        p1 = self.lv(kind="prs_topics", limit=4, offset=0)
        p2 = self.lv(kind="prs_topics", limit=4, offset=4)
        self.assertEqual([e.name for e in p1.entries + p2.entries],
                         [e.name for e in full.entries])
        self.assertEqual((p1.total_matches, p2.total_matches), (6, 6))
        self.assertEqual(len(self.lv(kind="prs_topics", limit=0).entries), 1)
        self.assertEqual(len(self.lv(kind="prs_topics", limit=10**6).entries), 6)
        self.assertEqual(self.lv(kind="prs_topics", offset=-5).entries[0].name, "Cancer")
        beyond = self.lv(kind="prs_topics", offset=99)
        self.assertEqual((beyond.entries, beyond.total_matches), ([], 6))
        self.assertEqual(beyond.next, [])
        m = self.lv(kind="mesh", limit=1)
        self.assertEqual((len(m.entries), m.total_matches), (1, 3))
        self.assertEqual(self.lv(kind="mesh", offset=999).entries, [])

    def test_contains_filter(self):
        """contains is a case-insensitive substring; for topics it also matches trait
        labels (a lay user's word is more likely a trait than a category); blank = unset."""
        self.assertEqual([e.name for e in self.lv(kind="prs_topics", contains="CANCER").entries],
                         ["Cancer"])
        by_trait = self.lv(kind="prs_topics", contains="trait 5")
        self.assertEqual([e.name for e in by_trait.entries], ["Cardiovascular disease"])
        self.assertEqual(by_trait.total_matches, 1)
        unset = self.lv(kind="prs_topics")
        for blank in ("", "   "):
            b = self.lv(kind="prs_topics", contains=blank)
            self.assertEqual([e.name for e in b.entries], [e.name for e in unset.entries])
            self.assertFalse(any("contains" in n for n in b.next))
        f = self.lv(kind="mesh", contains="DIAB")
        self.assertEqual([e.name for e in f.entries], ["Diabetes Mellitus"])
        self.assertEqual(self.lv(kind="mesh", contains="zzzz-nothing").total_matches, 0)

    def test_unknown_kind_is_a_structured_error(self):
        """A wrong kind must say what the valid values are, not return an empty list."""
        from mcp_server.schemas import ErrorOut
        out = self.lv(kind="bogus")
        self.assertIsInstance(out, ErrorOut)
        self.assertIn("prs_topics", out.message)
        self.assertIn("mesh", out.message)

    def test_missing_table_gives_empty_result_with_note(self):
        """A built file without the table is 'no vocabulary here' (with the resources'
        own wording), not a crash."""
        t = self.lv(self.no_topics, kind="prs_topics")
        self.assertEqual((t.total_matches, t.entries, t.notes),
                         (0, [], ["no PRS source built (run build_prs_models.py)"]))
        m = self.lv(self.no_topics, kind="mesh")
        self.assertEqual((m.total_matches, m.entries, m.notes),
                         (0, [], ["this corpus carries no MeSH data"]))

    def test_missing_database_file_is_not_found_error(self):
        """An absent database means 'not installed', which must not look like an empty
        vocabulary."""
        from mcp_server.schemas import ErrorOut
        gone = dict(self.paths, prs="/nonexistent/prs.db", pubmed="/nonexistent/p.db")
        for kind in ("prs_topics", "mesh"):
            out = self.lv(gone, kind=kind)
            self.assertIsInstance(out, ErrorOut, kind)
            self.assertEqual(out.error_type, "not_found")

    def test_next_strings_exact(self):
        """The paging hook is a ready call with exact quoting; limit and contains appear
        only when they differ from the default / are set, so the page size is kept."""
        self.assertEqual(self.lv(kind="prs_topics", limit=2).next,
                         ["list_vocabulary(kind='prs_topics', limit=2, offset=2)",
                          "polygenic_scores(topics=['Cancer'])"])
        self.assertEqual(self.lv(kind="prs_topics", contains="o", limit=2, offset=2).next[0],
                         "list_vocabulary(kind='prs_topics', contains='o', limit=2, offset=4)")
        m = self.lv(kind="mesh", limit=1)
        self.assertEqual(m.next, ["list_vocabulary(kind='mesh', limit=1, offset=1)"])
        self.assertEqual(self.lv(kind="prs_topics", limit=6).next,
                         ["polygenic_scores(topics=['Cancer'])"])
        self.assertEqual(self.lv(kind="mesh", limit=200).next, [])
        d = self.lv(kind="prs_topics", contains="o", limit=50)
        self.assertEqual(d.next, ["polygenic_scores(topics=['%s'])" % d.entries[0].name])

    def test_emitted_hooks_execute(self):
        """Every next string must run: the first topic hook returns scores (not an error),
        and the paging hook returns the following page. Topics were inserted before the
        precompute, so the polygenic_scores hook is not vacuous."""
        from mcp_server.schemas import ErrorOut, PrsOut
        with use(self.paths):
            out = self.lv(kind="prs_topics", limit=2)
            hook = "polygenic_scores(topics=['Cancer'])"
            self.assertIn(hook, out.next)
            res = _exec_hook(hook)
            self.assertNotIsInstance(res, ErrorOut)
            self.assertIsInstance(res, PrsOut)
            self.assertGreater(res.total_matches, 0)
            page = [h for h in out.next if h.startswith("list_vocabulary(")]
            self.assertEqual(len(page), 1)
            p2 = _exec_hook(page[0])
            self.assertNotIsInstance(p2, ErrorOut)
            self.assertEqual([e.name for e in p2.entries],
                             [e.name for e in self.lv(kind="prs_topics", limit=2,
                                                      offset=2).entries])
            m = _exec_hook(self.lv(kind="mesh", limit=1).next[0])
            self.assertNotIsInstance(m, ErrorOut)

    def test_unknown_kind_survives_the_mcp_boundary(self):
        """FastMCP validates the return value against the annotation; a tool annotated
        without ErrorOut would turn tool_guard's structured error into a ToolError."""
        from mcp_server.app import mcp
        _, payload = run(mcp.call_tool("list_vocabulary", {"kind": "bogus"}))
        err = payload["result"]
        self.assertTrue(err["error"])
        self.assertIn("prs_topics", err["message"])

    def test_default_limit_omitted_from_next(self):
        """With the default page size the paging hook must not spell out limit=, so a
        caller keeps the default; 51 descriptors leave exactly one more page."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        paths = build_world(d)
        c = sqlite3.connect(paths["pubmed"])
        c.execute("CREATE TABLE mesh (pmid TEXT, descriptor TEXT, major INTEGER, ui TEXT)")
        c.executemany("INSERT INTO mesh VALUES (?,?,?,?)",
                      [("1", f"Descriptor {i:02d}", 0, f"D{i:06d}") for i in range(51)])
        c.commit(); c.close()
        out = self.lv(paths, kind="mesh")
        self.assertEqual((len(out.entries), out.total_matches), (50, 51))
        self.assertEqual(out.next, ["list_vocabulary(kind='mesh', offset=50)"])

    def test_mesh_readers_reject_a_corpus_without_ui_column(self):
        """A missing column indicates an obsolete corpus, unlike a missing value."""
        from mcp_server.resources import mesh_vocabulary_resource
        from mcp_server.schemas import ErrorOut

        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        paths = build_world(d)
        c = sqlite3.connect(paths["pubmed"])
        c.execute("CREATE TABLE mesh (pmid TEXT, descriptor TEXT, major INTEGER)")
        c.executemany("INSERT INTO mesh VALUES (?,?,?)",
                      [("1", "Lactose Intolerance", 1), ("2", "Lactose Intolerance", 0),
                       ("2", "Milk", 0)])
        c.commit(); c.close()
        out = self.lv(paths, kind="mesh", contains="lactose")
        self.assertIsInstance(out, ErrorOut)
        self.assertEqual(out.entity, "pubmed")
        with use(paths):
            payload = json.loads(run(mesh_vocabulary_resource()))
        self.assertTrue(payload["error"])
        self.assertEqual(payload["entity"], "pubmed")

    def test_response_cap_truncates_page_and_resumes_after_kept(self):
        """A page over the response cap sheds trailing entries with the truncation signal,
        and the paging hook resumes right after the entries actually kept (no gap)."""
        long = {f"Topic {i:02d} " + "x" * 300: ["PGS001"] for i in range(12)}
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        paths = build_topics_world(d, long)
        with budget(2000):
            out = self.lv(paths, kind="prs_topics", limit=12)
        self.assertTrue(out.truncated)
        self.assertLess(len(out.entries), 12)
        self.assertEqual(out.total_matches, 12)
        self.assertIn(f"offset={len(out.entries)}", out.truncation)
        self.assertIn(f"offset={len(out.entries)})", out.next[0])
        self.assertTrue(out.next[0].startswith("list_vocabulary(kind='prs_topics', limit=12"))
        self.assertLessEqual(len(out.model_dump_json()), 2000)

    def test_cap_holds_when_truncating_the_last_page_adds_a_paging_hook(self):
        """A page that is the last one has no paging hook until truncation sheds entries;
        the hook it then gains must be counted against the budget."""
        long = {f"Topic {i:02d} " + "x" * 300: ["PGS001"] for i in range(12)}
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        paths = build_topics_world(d, long)
        with use(paths):
            full = run(__import__("mcp_server.vocabulary", fromlist=["x"])
                       .list_vocabulary(kind="prs_topics", limit=12))
        self.assertEqual(full.next[-1].startswith("polygenic_scores"), True)
        size = len(full.model_dump_json())
        for budget in range(size - 1, size - 700, -37):
            with budget_ctx(budget):
                out = self.lv(paths, kind="prs_topics", limit=12)
            if getattr(out, "entries", None):
                self.assertLessEqual(len(out.model_dump_json()), budget, budget)
                if out.truncated:
                    self.assertIn(f"offset={len(out.entries)})", out.next[0])

    def test_full_lists_equal_the_resources(self):
        """The tool must not drift from the resources it stands in for: same entries, same
        order, same values (the resources are capped, so lift the cap)."""
        from mcp_server.resources import mesh_vocabulary_resource, prs_topics_resource
        with use(self.paths), budget(10**9):
            topics = json.loads(run(prs_topics_resource()))["topics"]
            mesh = json.loads(run(mesh_vocabulary_resource()))["descriptors"]
        t = self.lv(kind="prs_topics", limit=200).entries
        self.assertEqual([(e.name, e.score_count, e.traits) for e in t],
                         [(x["topic"], x["score_count"], x["traits"]) for x in topics])
        m = self.lv(kind="mesh", limit=200).entries
        self.assertEqual([(e.name, e.ui, e.n, e.major_n) for e in m],
                         [(x["descriptor"], x["ui"], x["n"], x["major_n"]) for x in mesh])

    def test_registered_and_described(self):
        """The tool is registered and its description opens with 'Use when' like the rest."""
        from mcp_server.app import mcp
        tools_ = {t.name: t for t in run(mcp.list_tools())}
        self.assertIn("list_vocabulary", tools_)
        self.assertTrue(tools_["list_vocabulary"].description.startswith("Use when"))


def rf(sid, efo="EFO_1", rep="T", pct=50.0, cov=0.99, caveats=(), flag=None):
    from mcp_server.schemas import PrsEvidence, RiskFactor
    from mcp_server.scoring import EvidenceCounts
    return RiskFactor(evidence=PrsEvidence(**EvidenceCounts(observed=1)._asdict()), score_id=sid, trait_reported=rep, trait_efo=efo, raw_score=1.0,
                      variants_used=1, variants_mapped=1, variants_total=1, coverage=cov,
                      percentile=pct, ancestry_flag=flag, caveats=list(caveats))


def discover_set(factors):
    """discover's collapse input: a percentile and not homref_sensitive; NO grade filter
    (min_evidence is applied only after the collapse)."""
    return [f for f in factors if f.percentile is not None
            and "homref_sensitive" not in f.caveats]


class CollapseHelperTests(unittest.TestCase):
    def collapse(self, factors):
        from mcp_server.trait_rules import collapse_best_per_trait, prs_grade
        return {(f.trait_efo or f.trait_reported): (f.score_id, k)
                for f, k in collapse_best_per_trait(factors, prs_grade)}

    def test_tie_on_grade_and_coverage_resolved_by_lowest_score_id(self):
        """The tie-break must be deterministic and identical for both tools, or the same
        question gets different scores depending on the tool."""
        fs = [rf("PGS3"), rf("PGS1"), rf("PGS2")]
        self.assertEqual(self.collapse(fs), {"EFO_1": ("PGS1", 2)})
        self.assertEqual(self.collapse(discover_set(fs)), {"EFO_1": ("PGS1", 2)})

    def test_extras_do_not_change_the_kept_score_but_raise_k(self):
        """A no-percentile score is graded D and a homref_sensitive one C (registered in
        `_PRS_CAVEAT_CAP`), so a B member keeps winning in both tools; K differs by
        exactly the two extras (documented)."""
        fs = [rf("PGS5", cov=0.97), rf("PGS1", pct=None, cov=1.0,
                                      caveats=["no_reference_distribution"]),
              rf("PGS2", cov=1.0, caveats=["homref_sensitive"])]
        self.assertEqual(self.collapse(fs), {"EFO_1": ("PGS5", 2)})
        self.assertEqual(self.collapse(discover_set(fs)), {"EFO_1": ("PGS5", 0)})

    def test_trait_only_in_extras_is_absent_from_discover(self):
        """polygenic_scores(best_per_trait) lists a trait whose scores all lack a percentile
        or are homref_sensitive; discover never evaluates it. Documented divergence."""
        fs = [rf("PGS1", efo="EFO_9", pct=None, caveats=["no_reference_distribution"]),
              rf("PGS2", efo="EFO_9", caveats=["homref_sensitive"]), rf("PGS3")]
        self.assertEqual(set(self.collapse(fs)), {"EFO_9", "EFO_1"})
        self.assertEqual(set(self.collapse(discover_set(fs))), {"EFO_1"})

    def test_all_c_group_may_differ_now_that_homref_is_registered_at_c(self):
        """The cost of capping `homref_sensitive` at C instead of leaving it to the
        fail-closed D: in a trait group whose best discover member is C, an X-only
        homref member is also C and can win on coverage. Spec 1.1's invariant therefore
        holds for a B member, no longer for "a B or C member". Pinned so the narrowing is
        a decision on record, not something a later reader has to rediscover. Both are C,
        so neither reaches the default `min_evidence='B'` deck, and the kept factor still
        carries `homref_sensitive` in `caveats`."""
        fs = [rf("PGS1", cov=0.92, caveats=["low_coverage"]),
              rf("PGS2", cov=0.99, caveats=["homref_sensitive"])]
        self.assertEqual(self.collapse(fs), {"EFO_1": ("PGS2", 1)})
        self.assertEqual(self.collapse(discover_set(fs)), {"EFO_1": ("PGS1", 0)})

    def test_all_d_group_may_differ_by_documented_divergence(self):
        """When every discover member is D, an extra D member with higher coverage wins in
        polygenic_scores. Accepted behaviour (spec 1.1 invariant), pinned so a change is
        deliberate, not a bug fix by accident."""
        fs = [rf("PGS1", cov=0.92, caveats=["weird"]),
              rf("PGS2", pct=None, cov=0.99, caveats=["no_reference_distribution"])]
        self.assertEqual(self.collapse(fs), {"EFO_1": ("PGS2", 1)})
        self.assertEqual(self.collapse(discover_set(fs)), {"EFO_1": ("PGS1", 0)})

    def test_first_seen_trait_order_preserved(self):
        """Stable trait order keeps offset paging over collapsed results consistent."""
        from mcp_server.trait_rules import collapse_best_per_trait, prs_grade
        fs = [rf("PGS1", efo="EFO_B"), rf("PGS2", efo="EFO_A"), rf("PGS3", efo="EFO_B")]
        kept = collapse_best_per_trait(fs, prs_grade)
        self.assertEqual([f.score_id for f, _ in kept], ["PGS1", "PGS2"])


@contextlib.contextmanager
def perf_db(path):
    """Point PRS_PERF_DB at `path`, restoring the forced non-existent path (never popping)."""
    os.environ["PRS_PERF_DB"] = path
    try:
        yield
    finally:
        os.environ["PRS_PERF_DB"] = _NO_PERF


_GME = bpp._GME
_PSS = [["PSSE", "PGS001", "1000", "", "European"],
        ["PSSA", "PGS001", "9000", "", "African unspecified"],
        ["PSSM", "PGS004", "100", "", "European, African unspecified"],
        ["PSSG", "PGS006", "100", "", _GME],
        ["PSSO", "PGS007", "100", "", "European, Other"],
        ["PSSX", "PGS009", "50", "", "African American or Afro-Caribbean"]]
_PPM = [
    _m("PPM1", "PGS001", "PSSE", "PGPA", auroc="0.70 [0.60,0.80]"),
    _m("PPM2", "PGS001", "PSSE", "PGPB", auroc="0.65"),
    _m("PPM3", "PGS001", "PSSA", "PGPA", auroc="0.60"),
    _m("PPM4", "PGS002", "PSSA", "PGPA", beta="0.5 (0.1)"),
    _m("PPM5", "PGS004", "PSSM", "PGPA", auroc="0.6"),
    _m("PPM6", "PGS006", "PSSG", "PGPA", auroc="0.6"),
    _m("PPM7", "PGS007", "PSSO", "PGPA", auroc="0.6"),
    _m("PPM8", "PGS008", "PSSM", "PGPA", auroc="0.6"),
    _m("PPM9", "PGS008", "PSSE", "PGPA", auroc="0.6"),
]
_DEV = [[f"PGS00{i}", "PGPA", "Beta"] for i in range(1, 10)]


def _prs_specs(n=9, pct=50):
    return [_spec(f"PGS{i:03d}", f"Trait {i}", f"EFO_{i}", pct) for i in range(1, n + 1)]


class _PerfWorld(unittest.TestCase):
    """A PRS world (9 single-score traits at percentile 50) plus a performance catalog
    built by the real builder, in temp dirs."""
    specs = None

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"), prs=cls.specs or _prs_specs())
        cls.perf = build_perf(cls.tmp, _PPM, _PSS, _DEV)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def scores(self, perf=True, **kw):
        from mcp_server.tools import polygenic_scores
        kw.setdefault("limit", 100)
        with use(self.paths), perf_db(self.perf if perf is True else (perf or _NO_PERF)):
            return run(polygenic_scores(**kw))

    def by_id(self, out):
        return {f.score_id: f for f in out.factors}


class ValidationTests(_PerfWorld):
    def test_validation_block_counts_headline_and_ancestries(self):
        """The block must say how many evaluations exist, in which ancestries, and show one
        headline (matching ancestry, then external, then size) with the metric verbatim."""
        f = self.by_id(self.scores(population="EUR"))["PGS001"]
        v = f.validation
        self.assertEqual((v.evaluations, v.external_evaluations), (3, 1))
        self.assertEqual(v.ancestries, ["AFR", "EUR"])
        self.assertTrue(v.matches_population)
        h = v.headline          # EUR match first, then the external PPM2 beats larger PPM1
        self.assertEqual((h.metric, h.estimate, h.n, h.external, h.ancestry),
                         ("AUROC", 0.65, 1000, True, "European"))
        self.assertEqual(v.note, "3 evaluations (1 by another publication) in AFR, EUR")
        afr = self.by_id(self.scores(population="AFR"))["PGS001"].validation.headline
        self.assertEqual((afr.n, afr.ancestry), (9000, "African unspecified"))
        noh = self.by_id(self.scores())["PGS001"].validation
        self.assertIsNone(noh.matches_population)
        self.assertEqual(noh.headline.n, 1000)   # no population: external first, ancestry-blind
        self.assertEqual(noh.headline.external, True)

    def test_headline_without_ci_when_source_had_an_se(self):
        """An SE is not an interval; showing it as a CI would be false precision."""
        h = self.by_id(self.scores(population="AFR"))["PGS002"].validation.headline
        self.assertEqual((h.metric, h.estimate, h.ci_lower, h.ci_upper), ("Beta", 0.5, None, None))
        h = self.by_id(self.scores(population="EUR"))["PGS001"].validation.headline
        self.assertEqual((h.ci_lower, h.ci_upper), (None, None))   # PPM2 0.65 has no CI

    def test_zero_evaluations(self):
        """No published evaluation is a fact about the score: C at most, whatever the
        person's population (D10), with the reason named."""
        from mcp_server.discovery import _prs_basis
        from mcp_server.trait_rules import grade_prs
        for pop in ("EUR", None):
            f = self.by_id(self.scores(population=pop))["PGS003"]
            self.assertEqual(f.validation.evaluations, 0)
            self.assertIsNone(f.validation.headline)
            self.assertIn("no_published_evaluation", f.caveats)
            self.assertEqual(grade_prs(f.caveats, f.ancestry_flag), "C")
            self.assertEqual(f.validation.note, "no published evaluation in the PGS Catalog")
            self.assertEqual(_prs_basis(f.coverage, f.caveats, f.ancestry_flag,
                                        f.validation, pop),
                             "published PGS Catalog score; coverage 1.00; "
                             "no published evaluation in the PGS Catalog")

    def test_ancestry_mismatch_downgrades_to_c(self):
        """B needs an evaluation in the person's superpopulation: a score evaluated only in
        AFR must not be B for an EUR person. Unknown population: no downgrade."""
        from mcp_server.trait_rules import grade_prs
        g = lambda f: grade_prs(f.caveats, f.ancestry_flag)
        eur = self.by_id(self.scores(population="EUR"))
        self.assertEqual(g(eur["PGS001"]), "B")
        self.assertEqual(g(eur["PGS002"]), "C")
        self.assertIn("not_evaluated_in_population", eur["PGS002"].caveats)
        self.assertFalse(eur["PGS002"].validation.matches_population)
        self.assertEqual(eur["PGS002"].validation.note, "evaluated only in AFR samples; none in EUR")
        none = self.by_id(self.scores())
        self.assertEqual(g(none["PGS002"]), "B")
        self.assertNotIn("not_evaluated_in_population", none["PGS002"].caveats)
        bad = self.by_id(self.scores(population="XYZ"))
        # (the reference panel mismatch for 'XYZ' still gives C; the validation rule adds none)
        self.assertNotIn("not_evaluated_in_population", bad["PGS002"].caveats)
        self.assertIsNone(bad["PGS002"].validation.matches_population)

    def test_unmapped_and_mixed_ancestry_never_match(self):
        """Mixed and unmapped categories must not count as 'the person's ancestry': they
        are shown verbatim, no code appears, and the caveat applies."""
        eur = self.by_id(self.scores(population="EUR"))
        v = eur["PGS004"].validation
        self.assertEqual(v.ancestries, ["European|African unspecified"])
        self.assertFalse(v.matches_population)
        self.assertEqual(v.note,
                         "evaluated only in European|African unspecified samples; none in EUR")
        self.assertIn("not_evaluated_in_population", eur["PGS004"].caveats)
        self.assertEqual(eur["PGS006"].validation.ancestries, [_GME])
        self.assertFalse(eur["PGS006"].validation.matches_population)
        self.assertEqual(eur["PGS007"].validation.ancestries, ["European|Other"])
        self.assertFalse(eur["PGS007"].validation.matches_population)
        both = eur["PGS008"].validation          # mixed row plus a pure EUR row
        self.assertEqual(both.ancestries, ["EUR", "European|African unspecified"])
        self.assertTrue(both.matches_population)
        self.assertNotIn("not_evaluated_in_population", eur["PGS008"].caveats)
        afr = self.by_id(self.scores(population="AFR"))["PGS009"]   # PSSX has no rows: zero evals
        self.assertEqual(afr.validation.evaluations, 0)

    def test_population_normalised_for_validation_only(self):
        """' eur ' is read as EUR for validation, while reference-panel selection keeps
        comparing the raw string (so it gets today's mismatch behaviour)."""
        out = self.by_id(self.scores(population=" eur "))
        self.assertTrue(out["PGS001"].validation.matches_population)
        self.assertEqual(out["PGS001"].ancestry_flag, "reference_population_mismatch")
        self.assertEqual(out["PGS001"].reference_population, "EUR")

    def test_metric_values_never_change_the_grade(self):
        """A tiny AUROC and a big one grade identically: metric values are not comparable
        across scores (covariate-adjusted, unit-less OR/HR/Beta), so they never set a grade."""
        from mcp_server.trait_rules import grade_prs
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        weak = build_perf(d, [_m("PPM1", "PGS001", "PSSE", "PGPA", auroc="0.501")], _PSS, _DEV,
                          "weak.db")
        strong = build_perf(d, [_m("PPM1", "PGS001", "PSSE", "PGPA", auroc="0.99")], _PSS, _DEV,
                            "strong.db")
        grades = []
        for p in (weak, strong):
            f = self.by_id(self.scores(perf=p, population="EUR"))["PGS001"]
            grades.append(grade_prs(f.caveats, f.ancestry_flag))
        self.assertEqual(grades, ["B", "B"])

    def test_headline_order_size_then_id_null_size_last_and_not_reported(self):
        """Headline tie-breaks are deterministic: the larger sample beats the smaller id,
        an unknown sample size sorts last, and a missing ancestry cell is the literal
        'not reported' (never a code)."""
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        samples = [["PSSE", "PGS001", "1000", "", "European"],
                   ["PSSF", "PGS001", "5000", "", "European"],
                   ["PSSN", "PGS001", "", "", "European"]]
        perf = build_perf(d, [
            _m("PPM1", "PGS001", "PSSE", "PGPA", auroc="0.61"),
            _m("PPM2", "PGS001", "PSSF", "PGPA", auroc="0.62"),
            _m("PPM3", "PGS002", "PSSN", "PGPA", auroc="0.63"),
            _m("PPM4", "PGS002", "PSSE", "PGPA", auroc="0.64"),
            _m("PPM5", "PGS003", "PSSGONE", "PGPA", auroc="0.65")], samples, _DEV)
        by = self.by_id(self.scores(perf=perf, population="EUR"))
        self.assertEqual(by["PGS001"].validation.headline.estimate, 0.62)   # larger n, larger id
        self.assertEqual(by["PGS002"].validation.headline.estimate, 0.64)   # NULL n last
        v = by["PGS003"].validation
        self.assertEqual(v.ancestries, ["not reported"])
        self.assertIsNone(v.headline.ancestry)
        self.assertEqual(v.note, "evaluated only in not reported samples; none in EUR")

    def test_validation_decides_the_collapse_winner_in_both_tools(self):
        """Two scores of one trait, the lower id evaluated only in AFR: for an EUR person
        the validation-driven grade must make the other score the one kept by
        best_per_trait AND by discover; otherwise the grade rule would be decoration."""
        from mcp_server.tools import discover, polygenic_scores
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        paths = build_world(os.path.join(d, "w"), prs=[
            _spec("PGS001", "Trait One", "EFO_1", 99), _spec("PGS002", "Trait One", "EFO_1", 99)])
        perf = build_perf(d, [_m("PPM1", "PGS001", "PSSA", "PGPA", auroc="0.7"),
                              _m("PPM2", "PGS002", "PSSE", "PGPA", auroc="0.7")], _PSS, _DEV)
        with use(paths), perf_db(perf):
            ps = run(polygenic_scores(best_per_trait=True, population="EUR"))
            di = run(discover(lens="polygenic_extremes", population="EUR",
                              min_evidence="C"))
            plain = run(polygenic_scores(best_per_trait=True))   # unknown population
        self.assertEqual([f.score_id for f in ps.factors], ["PGS002"])
        self.assertEqual([i.id for i in di.insights], ["PGS002"])
        self.assertEqual([f.score_id for f in plain.factors], ["PGS001"])

    def test_malformed_performance_values_degrade_with_unreadable_note(self):
        """A file whose values have the wrong type must not crash polygenic_scores,
        discover or genome_summary; the note says unreadable (not 'not built')."""
        from mcp_server.polygenic_scores import PERF_UNREADABLE_NOTE
        from mcp_server.tools import discover, genome_summary, polygenic_scores
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        bad = build_perf(d, _PPM, _PSS, _DEV)
        c = sqlite3.connect(bad)
        c.execute("UPDATE prs_performance SET n_individuals='many', external='x'")
        c.commit(); c.close()
        with use(self.paths), perf_db(bad):
            out = run(polygenic_scores(limit=100, population="EUR"))
            di = run(discover(lens="polygenic_extremes", population="EUR"))
            gs = run(genome_summary())
        self.assertEqual(out.notes, [PERF_UNREADABLE_NOTE])
        self.assertTrue(all(f.validation is None for f in out.factors))
        self.assertIn(PERF_UNREADABLE_NOTE, di.notes)
        self.assertFalse(any("polygenic scores are not precomputed" in n for n in gs.notes))

    def test_no_note_when_file_present_even_for_empty_page(self):
        """The 'not built' note is only for a missing file/table, not an empty page."""
        for kw in ({"trait": "nomatchtrait"}, {"min_coverage": 1.5}):
            out = self.scores(population="EUR", **kw)
            self.assertEqual(out.notes, [], kw)


class PerfMissingTests(_PerfWorld):
    def test_missing_file_degrades_on_every_path(self):
        """With the performance file absent, validation is null, grades are exactly the
        pre-feature ones, and a single note says so on every path including empty ones
        (an empty result must not look like a clean bill)."""
        from mcp_server.polygenic_scores import PERF_MISSING_NOTE
        from mcp_server.trait_rules import grade_prs
        out = self.scores(perf=False, population="EUR")
        self.assertEqual(out.notes, [PERF_MISSING_NOTE])
        for f in out.factors:
            self.assertIsNone(f.validation)
            self.assertEqual(grade_prs(f.caveats, f.ancestry_flag), "B")
            self.assertEqual(f.caveats, [])
        for kw in ({"trait": "nomatchtrait"}, {"min_coverage": 1.5},
                   {"best_per_trait": True}):
            o = self.scores(perf=False, **kw)
            self.assertEqual(o.notes[0], PERF_MISSING_NOTE, kw)
            self.assertEqual(o.notes.count(PERF_MISSING_NOTE), 1, kw)

    def test_missing_table_is_treated_as_missing_file(self):
        """A file without the table (corrupt or wrong file) degrades the same way."""
        from mcp_server.polygenic_scores import PERF_MISSING_NOTE
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        bad = os.path.join(d, "bad.db")
        c = sqlite3.connect(bad); c.execute("CREATE TABLE other(x)"); c.commit(); c.close()
        out = self.scores(perf=bad)
        self.assertEqual(out.notes, [PERF_MISSING_NOTE])
        self.assertTrue(all(f.validation is None for f in out.factors))
        junk = os.path.join(d, "junk.db")
        with open(junk, "wb") as fh:
            fh.write(b"not a sqlite file" * 100)
        self.assertEqual(self.scores(perf=junk).notes, [PERF_MISSING_NOTE])

    def test_discover_carries_the_note_once_on_every_path(self):
        """discover grades without the validation signal in this state, so it must say so
        once, even when there is nothing in a tail (fail loud)."""
        from mcp_server.polygenic_scores import PERF_MISSING_NOTE
        from mcp_server.tools import discover
        with use(self.paths), perf_db(_NO_PERF):
            out = run(discover(lens="polygenic_extremes", population="EUR"))
        self.assertEqual(out.notes.count(PERF_MISSING_NOTE), 1)
        self.assertIn("no trait in a tail", " ".join(out.notes))
        self.assertEqual(out.notes[-1], PERF_MISSING_NOTE)
        for i in out.insights:
            self.assertIn("no validation metric stored", i.evidence.basis)

    def test_discover_with_perf_data_uses_new_grade_and_basis(self):
        """discover grades with the same rule: an AFR-only score is C for an EUR person and
        the basis says what was measured instead of 'no validation metric stored'."""
        from mcp_server.tools import discover
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        paths = build_world(os.path.join(d, "w"), prs=_prs_specs(2, pct=99))
        perf = build_perf(d, [_m("PPM1", "PGS001", "PSSE", "PGPA", auroc="0.7"),
                              _m("PPM2", "PGS002", "PSSA", "PGPA", auroc="0.7")], _PSS, _DEV)
        with use(paths), perf_db(perf):
            out = run(discover(lens="polygenic_extremes", population="EUR",
                               min_evidence="C"))
        by = {i.id: i for i in out.insights}
        self.assertEqual(by["PGS001"].evidence.grade, "B")
        self.assertEqual(by["PGS002"].evidence.grade, "C")
        # the `score-level: ` prefix of claim-evidence spec §3 sits in front of the
        # unchanged _prs_basis text
        self.assertEqual(by["PGS001"].evidence.basis,
                         "score-level: published PGS Catalog score; coverage 1.00; PGS "
                         "Catalog evaluations: 1 (0 by another publication) in EUR")
        self.assertEqual(by["PGS002"].evidence.basis,
                         "score-level: published PGS Catalog score; coverage 1.00; PGS "
                         "Catalog evaluations: 1 (0 by another publication) in AFR; no "
                         "published evaluation in the person's ancestry (EUR)")
        self.assertNotIn("not built", " ".join(out.notes))

    def test_genome_summary_unaffected_by_performance_file(self):
        """genome_summary reads NotFound(entity != 'prs') as 'not precomputed'; the missing
        performance file must never leak as such a note."""
        from mcp_server.tools import genome_summary
        with use(self.paths):
            with perf_db(_NO_PERF):
                a = run(genome_summary())
            with perf_db(self.perf):
                b = run(genome_summary())
        self.assertEqual(a.annotation.polygenic_scores_evaluated,
                         b.annotation.polygenic_scores_evaluated)
        self.assertEqual(a.notes, b.notes)
        self.assertFalse(any("polygenic scores are not precomputed" in n for n in a.notes))


class GradeRuleTests(unittest.TestCase):
    def test_grade_table(self):
        """The grade is a pure function of caveats and the mismatch flag: each new token
        gives C alone, an unknown token still fails closed to D, nothing gives A."""
        from mcp_server.trait_rules import grade_prs
        for caveats, flag, want in [
                ([], None, "B"), (["palindromic"], None, "B"),
                (["no_published_evaluation"], None, "C"),
                (["not_evaluated_in_population"], None, "C"),
                (["low_coverage"], None, "C"), ([], "reference_population_mismatch", "C"),
                (["no_published_evaluation", "palindromic"], None, "C"),
                (["something_new"], None, "D"),
                (["no_published_evaluation", "something_new"], None, "D")]:
            self.assertEqual(grade_prs(caveats, flag), want, (caveats, flag))

    def test_basis_pins(self):
        """`_prs_basis` keeps the old string without validation; with validation it never
        also says 'no validation metric stored'."""
        from mcp_server.schemas import PrsValidation
        from mcp_server.discovery import _prs_basis
        self.assertEqual(_prs_basis(0.99, [], None),
                         "published PGS Catalog score; coverage 0.99; no validation metric stored")
        v = PrsValidation(evaluations=1, external_evaluations=0, ancestries=["EUR"],
                          matches_population=False, note="x")
        self.assertEqual(
            _prs_basis(0.99, ["not_evaluated_in_population"], None, v, "AFR"),
            "published PGS Catalog score; coverage 0.99; PGS Catalog evaluations: 1 "
            "(0 by another publication) in EUR; no published evaluation in the person's "
            "ancestry (AFR)")
        z = PrsValidation(evaluations=0, external_evaluations=0, ancestries=[], note="x")
        s = _prs_basis(0.5, ["no_published_evaluation", "low_coverage"], None, z, None)
        self.assertEqual(s.count("no published evaluation in the PGS Catalog"), 1)
        self.assertNotIn("no validation metric stored", s)
        self.assertTrue(s.endswith("; low coverage (below 0.95)"))


def _tail_specs():
    """Every trait in a tail so discover drops nothing; several multi-score traits."""
    return [_spec("PGS001", "Trait One", "EFO_1", 2), _spec("PGS002", "Trait One", "EFO_1", 99),
            _spec("PGS003", "Trait One", "EFO_1", 98),
            _spec("PGS004", "Trait Two", "EFO_2", 97), _spec("PGS005", "Trait Two", "EFO_2", 3),
            _spec("PGS006", "Trait Six", "EFO_6", 1),
            _spec("PGS007", None, "EFO_Y,EFO_X", 96), _spec("PGS008", None, "EFO_X, EFO_Y", 4),
            _spec("PGS009", "no efo", None, 99)]


class BestPerTraitTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.paths = build_world(os.path.join(cls.tmp, "w"), prs=_tail_specs())
        cls.single = build_world(os.path.join(cls.tmp, "s"),
                                 prs=[_spec("PGS001", "A", "EFO_1", 50),
                                      _spec("PGS002", "B", "EFO_2", 60)])

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def ps(self, paths=None, **kw):
        from mcp_server.tools import polygenic_scores
        kw.setdefault("limit", 100)
        with use(paths or self.paths):
            return run(polygenic_scores(**kw))

    def test_equals_discover_choice(self):
        """The brief's requirement: best_per_trait keeps the score discover keeps for each
        trait (one shared helper), compared end to end on a fixture where discover drops
        nothing."""
        from mcp_server.tools import discover
        from mcp_server.trait_rules import trait_key
        with use(self.paths):
            d = run(discover(lens="polygenic_extremes", min_evidence="D", limit=100))
        self.assertEqual(d.total_matches, 5)
        ps = self.ps(best_per_trait=True)
        key = lambda f: trait_key(f.trait_efo, f.trait_reported, f.score_id)
        by_id = {f.score_id: key(f) for f in self.ps().factors}
        self.assertEqual({(by_id[i.id], i.id) for i in d.insights},
                         {(key(f), f.score_id) for f in ps.factors})

    def test_total_matches_counts_trait_keys_and_k(self):
        """total_matches counts collapsed results so paging is honest; K says how many
        other scores were hidden."""
        ps = self.ps(best_per_trait=True)
        self.assertEqual(ps.total_matches, 5)
        self.assertEqual({f.score_id: f.other_scores_for_trait for f in ps.factors},
                         {"PGS001": 2, "PGS004": 1, "PGS006": 0, "PGS007": 1, "PGS009": 0})
        full = self.ps()
        self.assertEqual(full.total_matches, 9)
        self.assertTrue(all(f.other_scores_for_trait is None for f in full.factors))

    def test_paging_walks_every_trait_once_in_stable_order(self):
        """Collapse happens before sorting and paging, so limit=1 pages see each trait
        exactly once in the unpaged order."""
        whole = [f.score_id for f in self.ps(best_per_trait=True).factors]
        paged = []
        args = dict(best_per_trait=True, limit=1)
        for _ in range(5):
            out = self.ps(**args)
            args = next_args(out) if out.more_results else {}
            self.assertEqual(out.total_matches, 5)
            paged += [f.score_id for f in out.factors]
        self.assertEqual(paged, whole)
        self.assertIsNone(out.more_results)

    def test_collapse_note_iff_something_collapsed(self):
        """The note exists to tell the model results were reduced; with nothing reduced,
        or without the option, it would be noise."""
        multi = self.ps(best_per_trait=True)
        self.assertTrue(any("one score per trait" in n for n in multi.notes))
        self.assertFalse(any("one score per trait" in n for n in self.ps().notes))
        one = self.ps(self.single, best_per_trait=True)
        self.assertEqual(one.total_matches, 2)
        self.assertFalse(any("one score per trait" in n for n in one.notes))

    def test_empty_paths_with_best_per_trait(self):
        """Early return and min_coverage all-drop still behave."""
        for kw in ({"trait": "nomatchtrait"}, {"min_coverage": 1.5}):
            out = self.ps(best_per_trait=True, **kw)
            self.assertEqual(out.factors, [], kw)


class FindingCallTests(unittest.TestCase):
    """Part 3: query_findings snpedia results carry `call` like discover insights."""

    def _findings(self, dpgq):
        from mcp_server.tools import query_findings
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        paths = build_world(d, dpgq=dpgq)
        with use(paths):
            return {f.id: f for f in run(query_findings(limit=100)).findings}

    def test_call_filled_from_the_matched_genome_row(self):
        """A model reading an odds ratio needs to know the call behind it: depth, genotype
        quality and the low-confidence flag come from the exact genome row matched."""
        fs = self._findings(True)
        ok = fs["rs101"].call
        self.assertEqual((ok.dp, ok.gq, ok.filter, ok.low_confidence), (40, 99, "PASS", False))
        low = fs["rs106"].call
        self.assertEqual((low.dp, low.gq, low.low_confidence), (4, 99, True))
        unknown = fs["rs107"].call
        self.assertEqual((unknown.dp, unknown.gq, unknown.low_confidence), (None, None, False))

    def test_call_without_dp_gq_measurements(self):
        """A VCF without DP/GQ must still work, unknown depth/quality is None
        (unknown, not low) and only the filter decides low_confidence."""
        fs = self._findings(False)
        c = fs["rs106"].call
        self.assertEqual((c.dp, c.gq, c.filter, c.low_confidence), (None, None, "PASS", False))

    def _edited(self, dpgq, sql):
        from mcp_server.tools import query_findings
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        paths = build_world(d, dpgq=dpgq)
        c = sqlite3.connect(paths["genome"]); c.execute(sql); c.commit(); c.close()
        with use(paths):
            return {f.id: f for f in run(query_findings(limit=100)).findings}

    def test_low_gq_and_non_pass_filter_are_low_confidence(self):
        """Each of the three signals alone must flag a call: a good depth with a poor
        genotype quality, or a failed filter, is still a call to be careful with."""
        fs = self._edited(True, "UPDATE variants SET gq=5 WHERE rsid='rs101'")
        self.assertEqual((fs["rs101"].call.gq, fs["rs101"].call.dp, fs["rs101"].call.low_confidence),
                         (5, 40, True))
        fs = self._edited(True, "UPDATE variants SET filter='LowQual' WHERE rsid='rs101'")
        self.assertEqual((fs["rs101"].call.filter, fs["rs101"].call.low_confidence),
                         ("LowQual", True))
        self.assertFalse(fs["rs102"].call.low_confidence)

    def test_non_pass_filter_without_dp_gq_measurements(self):
        """On a genome without dp/gq the filter alone still decides low_confidence."""
        fs = self._edited(False, "UPDATE variants SET filter='LowQual' WHERE rsid='rs101'")
        c = fs["rs101"].call
        self.assertEqual((c.dp, c.gq, c.filter, c.low_confidence), (None, None, "LowQual", True))

    def test_pmid_and_genoset_findings_have_no_call(self):
        """Only a snpedia finding has a matched genome row; a paper or a rule has no call
        to assess, so `call` must stay null rather than invent one."""
        from mcp_server.tools import query_findings
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        with use(build_world(d)):
            out = run(query_findings(keyword=["rare good thing", "zebrafishword"],
                                     limit=100))
            gs = run(query_findings(limit=100))
        self.assertTrue(any(f.type == "pmid" for f in out.findings))
        self.assertTrue(any(f.type == "genoset" for f in gs.findings))
        for f in out.findings + gs.findings:
            self.assertEqual(f.call is not None, f.type == "snpedia", f.type)


if __name__ == "__main__":
    unittest.main()
