"""Hermetic tests for the `lineage()` tool and its data build (specs/lineage/spec.md).

Genomes are small SQLite fixtures; miniature mtDNA/Y bundles and archaic panels are written
to temp files and injected through the module-level path variables (caches reset). The
shipped `lineage_mt.json` is used for the real-tree and HaploGrep-agreement tests; the
shipped `lineage_y.json` and `archaic_panel.json` are only structure/schema-checked.
"""

from __future__ import annotations

import ast
import asyncio
import contextlib
import hashlib
import io
import json
import logging
import os
import re
import shutil
import sqlite3
import tarfile
import tempfile
import unittest
import zipfile
from contextlib import closing, contextmanager
from itertools import permutations
from unittest import mock

try:                      # one module object under both run modes (as test_fun_traits.py)
    import test_discover as td
except ImportError:
    from tests import test_discover as td

import build_lineage_data as B
from mcp_server import genome_context, summary_checks, trait_panel
from mcp_server import config, finer_ancestry, lineage as L, variant_stats
from mcp_server.schemas import ErrorOut
from mcp_server.server import mcp
from mcp_server.tools import discover, genome_summary, infer_ancestry
from tests import stamp_coverage

for _name in ("genoscope.lineage", "genoscope.panel"):
    logging.getLogger(_name).propagate = False   # expected warnings stay off stderr
    logging.getLogger(_name).addHandler(logging.NullHandler())

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SHIPPED_MT = os.path.join(ROOT, "mcp_server", "lineage_mt.json")
SHIPPED_Y = os.path.join(ROOT, "mcp_server", "lineage_y.json")
SHIPPED_ARCHAIC = os.path.join(ROOT, "mcp_server", "archaic_panel.json")
FORBIDDEN = re.compile(r"\b(male|female|man|woman|sex|gender)\b", re.I)


def run(coro):
    return asyncio.run(coro)


def _read(path, mode="r"):
    with open(path, mode) as fh:
        return fh.read()


# ── fixtures ──────────────────────────────────────────────────────────────────────────
def _write_genome(path, rows, *, total_variants=None, autosomes=False, callable=None):
    """rows: (chrom, pos, ref, alt, gt[, filter[, dp, gq]]). `total_variants` writes the meta
    value `looks_like_wgs` reads; `autosomes` adds one row on every autosome."""
    c = sqlite3.connect(path)
    c.executescript("""
        CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER, rsid TEXT,
            ref TEXT, alt TEXT, qual REAL, filter TEXT, gt TEXT, dp INTEGER, gq INTEGER, info TEXT);
        CREATE INDEX idx_pos ON variants(chrom, pos);""")
    allrows = list(rows)
    if autosomes:
        allrows += [(str(i), 1000, "A", "G", "0/1") for i in range(1, 23)]
    for r in allrows:
        chrom, pos, ref, alt, gt = r[:5]
        filt = r[5] if len(r) > 5 else "PASS"
        dp, gq = (r[6], r[7]) if len(r) > 7 else (40, 99)
        c.execute("INSERT INTO variants(chrom,pos,rsid,ref,alt,qual,filter,gt,dp,gq) "
                  "VALUES (?,?,NULL,?,?,60,?,?,?,?)", (chrom, pos, ref, alt, filt, gt, dp, gq))
    c.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    c.execute("INSERT INTO meta VALUES ('build', 'GRCh37')")
    count = len(allrows) if total_variants is None else total_variants
    c.execute("INSERT INTO meta VALUES ('total_variants', ?)", (str(count),))
    if callable is not None:
        c.execute("CREATE TABLE callable_regions (chrom TEXT, start INTEGER, end INTEGER, "
                  "status TEXT, mean_dp REAL)")
        c.executemany("INSERT INTO callable_regions VALUES (?,?,?,?,30.0)", callable)
        stamp_coverage(c)
    c.commit()
    c.close()
    return path


class _Base(unittest.TestCase):
    """Temp dir per test, caches reset, GENOME_DB restored, ancestry inference stubbed."""

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self._prev_env = {k: os.environ.get(k) for k in ("GENOME_DB", "SNPEDIA_DB",
                                                          "FINER_ANCESTRY_DB",
                                                          "GENOSCOPE_MAX_RESPONSE_CHARS")}
        os.environ["SNPEDIA_DB"] = os.path.join(self.tmp, "absent-snpedia.db")
        # no finer-ancestry panel here: these tests are about the other three sections, and
        # a developer's installed panel must not change what they measure
        os.environ["FINER_ANCESTRY_DB"] = os.path.join(self.tmp, "absent-finer.db")
        self._paths = (L._MT_PATH, L._Y_PATH, L._ARCHAIC_PATH)
        L._reset_caches()
        finer_ancestry.clear_panel_cache()
        genome_context.REF_MISMATCH_LOGGED.clear()
        trait_panel._PANEL_CACHE = None

    def tearDown(self):
        L._MT_PATH, L._Y_PATH, L._ARCHAIC_PATH = self._paths
        L._reset_caches()
        finer_ancestry.clear_panel_cache()
        trait_panel._PANEL_CACHE = None
        for k, v in self._prev_env.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        shutil.rmtree(self.tmp, ignore_errors=True)

    def genome(self, rows, name="g.db", **kw):
        path = os.path.join(self.tmp, name)
        if os.path.exists(path):
            os.remove(path)
        p = _write_genome(path, rows, **kw)
        os.environ["GENOME_DB"] = p
        return p

    def write(self, name, obj):
        p = os.path.join(self.tmp, name)
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(obj if isinstance(obj, str) else json.dumps(obj))
        return p

    def tool(self, population=None):
        return L._lineage(population)


def _mt():
    t = L._load_mt()
    assert not isinstance(t, str), t
    return t


def _mrow(pos, ref, alt, gt="1/1", filt="PASS", dp=50, gq=60):
    return {"chrom": "chrM", "pos": pos, "ref": ref, "alt": alt, "gt": gt, "filter": filt,
            "dp": dp, "gq": gq}


def _tok_pos(t):
    return int(re.match(r"\d+", t).group())


def _rows_from_tokens(tokens, rcrs):
    """Expected-set tokens -> hom-alt chrM rows whose REF is the rCRS base (plan step 3):
    SNV -> one row; a run of `{p}d` -> one anchored deletion; `{p}.1X`, `{p}.2Y` -> one
    anchored insertion. Returns None for tokens rows cannot express (`.X` forms)."""
    rows, dels, ins = [], [], {}
    for t in sorted(tokens, key=lambda x: (_tok_pos(x), x)):
        m = re.fullmatch(r"(\d+)([ACGT])", t)
        if m:
            p = int(m.group(1))
            rows.append(_mrow(p, rcrs[p - 1], m.group(2)))
            continue
        m = re.fullmatch(r"(\d+)d", t)
        if m:
            dels.append(int(m.group(1)))
            continue
        m = re.fullmatch(r"(\d+)\.(\d+)([ACGT])", t)
        if not m:
            return None
        ins.setdefault(int(m.group(1)), {})[int(m.group(2))] = m.group(3)
    i = 0
    while i < len(dels):
        j = i
        while j + 1 < len(dels) and dels[j + 1] == dels[j] + 1:
            j += 1
        p, q = dels[i], dels[j]
        rows.append(_mrow(p - 1, rcrs[p - 2:q], rcrs[p - 2]))
        i = j + 1
    for p, d in ins.items():
        if sorted(d) != list(range(1, len(d) + 1)):
            return None
        rows.append(_mrow(p, rcrs[p - 1], rcrs[p - 1] + "".join(d[k] for k in sorted(d))))
    return rows


def _expected(tree, name):
    return tree.expected[tree.names.index(name)]


# ── build script: mtDNA (tiny inputs) ─────────────────────────────────────────────────
_TINY_TREE = """<?xml version="1.0"?>
<phylotree><haplogroup name="H2a2a1"><details></details>
 <haplogroup name="A"><details><poly>100G</poly><poly>302.1CC</poly></details>
  <haplogroup name="A1"><details><poly>100G!</poly><poly>200T</poly></details>
   <haplogroup name="A1a"><details><poly>100G!!</poly></details></haplogroup>
  </haplogroup>
 </haplogroup>
</haplogroup></phylotree>"""
_TINY_WEIGHTS = "100G\t5.0\t3\t5\t5\t5\n200T\t2.0\t1\t2\t2\t2\n302.1CC\t7.0\t1\t7\t7\t7\n" \
                "302.1C\t3.0\t1\t3\t3\t3\n100G!\t4.0\t1\t4\t4\t4\n"
_TINY_RULES = "error,expected\n302.1CC,309.1C 309.2C\n513.1CA,524.1AC\n"
_TINY_YAML = 'id: x\nhotspots:\n  - "309.1C"\n  - "309.1CC"\n  - "524.1AC"\n  - "16519C"\ngenes:\n - "X"\n'


def _tiny_rcrs():
    return ">rCRS\n" + ("A" * 3106 + "N" + "A" * (16569 - 3107)) + "\n"


def _tiny_files(**over):
    f = {"tree.xml": _TINY_TREE, "weights.txt": _TINY_WEIGHTS, "rules.csv": _TINY_RULES,
         "tree.yaml": _TINY_YAML, "rcrs.fasta": _tiny_rcrs()}
    f.update(over)
    return f


_NO_EXPECT = {"nodes": None, "polys": None, "rules_rows": None, "hotspots": None}


@contextmanager
def tiny_mt_env(tmp, **over):
    """A download dir with a tiny phylotree zip, SOURCES/inner digests/notice pinned to it."""
    ddir = os.path.join(tmp, "dl")
    out = os.path.join(tmp, "out")
    os.makedirs(ddir)
    os.makedirs(out)
    files = _tiny_files(**over)
    zpath = os.path.join(ddir, B.SOURCES["phylotree_rcrs"]["file"])
    with zipfile.ZipFile(zpath, "w") as z:
        for n, t in files.items():
            z.writestr(n, t)
    digest = B.sha256_file(zpath)
    notice = os.path.join(tmp, "NOTICE.md")
    with open(notice, "w") as fh:
        fh.write(f"{B.SOURCES['phylotree_rcrs']['name']} {digest}\n")
    src = dict(B.SOURCES)
    src["phylotree_rcrs"] = dict(src["phylotree_rcrs"], sha256=digest)
    inner = {n: hashlib.sha256(files[n].encode()).hexdigest()
             for n in ("tree.xml", "weights.txt")}
    with mock.patch.object(B, "SOURCES", src), mock.patch.object(B, "MT_INNER_SHA256", inner), \
            mock.patch.object(B, "MT_EXPECTED", dict(_NO_EXPECT)), \
            mock.patch.object(B, "NOTICE_PATH", notice):
        yield ddir, out, notice


def _main(args):
    err, outp = io.StringIO(), io.StringIO()
    with contextlib.redirect_stderr(err), contextlib.redirect_stdout(outp):
        code = B.main(args)
    return code, outp.getvalue() + err.getvalue()


class BuildMtTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_insertion_tokens_expand_to_per_base_form(self):
        """Why: the tree, rules and hotspot list must share one token form, otherwise a
        compound hotspot such as 309.1CC never matches the per-base profile and survives."""
        self.assertEqual(B.expand_insertion("302.1CC"), ["302.1C", "302.2C"])
        self.assertEqual(B.expand_insertion("309.1CC"), ["309.1C", "309.2C"])
        self.assertEqual(B.expand_insertion("524.1AC"), ["524.1A", "524.2C"])
        self.assertEqual(B.expand_insertion("524.1AC!"), ["524.1A!", "524.2C!"])
        self.assertEqual(B.expand_insertion("573.XC"), ["573.XC"])
        self.assertEqual(B.expand_insertion("263G"), ["263G"])

    def test_weight_expansion_keeps_full_weight_and_counts_collisions(self):
        """Why: the spec's rule is that every expanded token inherits the full weight (no
        division) and a collision keeps the larger one, all within [1, 10], visibly counted."""
        w, st = B.parse_weights(_TINY_WEIGHTS)
        self.assertEqual(w["302.1C"], 7.0)          # collision with the 3.0 row: larger kept
        self.assertEqual(w["302.2C"], 7.0)
        self.assertEqual(st["rows_expanded"], 1)
        self.assertEqual(st["tokens_from_expansion"], 2)
        self.assertEqual(st["collisions"], 1)
        self.assertEqual(st["backmutation_rows_dropped"], 1)
        self.assertNotIn("100G!", w)
        self.assertTrue(all(1 <= v <= 10 for v in w.values()))

    def test_bang_bang_is_counted_and_kept(self):
        """Why: `X!!` re-adds a reverted mutation; dropping it would make a sub-branch miss
        a mutation it carries."""
        nodes = B.parse_tree_xml(_TINY_TREE)
        nodes, _ = B.expand_tree(nodes)
        counts = B.check_back_mutations(nodes)
        self.assertEqual(counts, {"bang": 1, "bang_bang": 1, "unmatched": 0})
        sets = B.expected_sets(nodes)
        self.assertIn("100G", sets[3])
        self.assertNotIn("100G", sets[2])

    def test_unmatched_back_mutation_fails_the_build(self):
        """Why: an `X!` with no `X` above it means the `!` notation is not what we think;
        the build must stop rather than guess semantics."""
        bad = _TINY_TREE.replace("<poly>100G!</poly>", "<poly>999T!</poly>")
        with self.assertRaises(B.BuildError):
            B.build_mt(_tiny_files(**{"tree.xml": bad}), expected=_NO_EXPECT)
        with tiny_mt_env(self.tmp, **{"tree.xml": bad}) as (ddir, out, _):
            code, text = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
        self.assertEqual(code, 1)
        self.assertIn("unmatched", text)
        self.assertEqual(os.listdir(out), [])

    def test_ignored_tokens_are_removed_from_polys_and_weights(self):
        """Why: a hotspot left in the tree would be permanently 'missing expected' for
        every sample, because profiles drop hotspots."""
        nodes = [["R", -1, []], ["A", 0, ["16519C", "100G", "3107C"]]]
        n2, w2, removed, wr = B.strip_ignored(nodes, {"16519C": 2.0, "100G": 3.0},
                                              ["16519C"], [3107])
        self.assertEqual(n2[1][2], ["100G"])
        self.assertEqual((removed, wr), (2, 1))
        self.assertEqual(w2, {"100G": 3.0})

    def test_measured_insertion_form_is_recorded_and_output_is_per_base(self):
        """Why: the token form is measured, not assumed; the shipped bundle must contain
        only per-base insertion tokens, which is what the loader accepts."""
        bundle, rep = B.build_mt(_tiny_files(), expected=_NO_EXPECT)
        form = rep["insertion_form"]
        self.assertEqual(form["tree_polys"]["multi_base"], 1)
        self.assertEqual(form["hotspots"]["multi_base"], 2)
        toks = [t for _, _, p in bundle["nodes"] for t in p] + list(bundle["weights"]) \
            + bundle["ignored"] + [t for r in bundle["rules"] for side in r for t in side]
        self.assertFalse([t for t in toks if re.fullmatch(r"\d+\.\d+[ACGT]{2,}!*", t)])
        self.assertEqual(bundle["insertion_form"], "per_base")

    def test_real_run_shape_is_byte_identical_and_notice_checked(self):
        """Why: the checked-in bundle must be reproducible from pinned sources, and the
        notice file must name every source before anything is written."""
        with tiny_mt_env(self.tmp) as (ddir, out, _):
            code, text = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
            self.assertEqual(code, 0, text)
            first = _read(os.path.join(out, "lineage_mt.json"), "rb")
            code, _ = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
            self.assertEqual(code, 0)
            self.assertEqual(first, _read(os.path.join(out, "lineage_mt.json"), "rb"))
        data = json.loads(first)
        self.assertEqual(data["provenance"]["sources"][0]["name"],
                         B.SOURCES["phylotree_rcrs"]["name"])

    def test_notice_missing_a_source_exits_1_and_writes_nothing(self):
        """Why: the notice and the provenance must not drift; --only mt ignores Y sources."""
        with tiny_mt_env(self.tmp) as (ddir, out, notice):
            code, _ = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
            self.assertEqual(code, 0)               # Y sources absent from the notice: fine
            os.remove(os.path.join(out, "lineage_mt.json"))
            with open(notice, "w") as fh:
                fh.write("nothing here")
            code, text = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
        self.assertEqual(code, 1)
        self.assertIn("notice", text)
        self.assertEqual(os.listdir(out), [])

    def test_repo_internal_download_dir_and_bad_usage_exit_2(self):
        """Why: downloads must never land inside the repository; usage errors are exit 2."""
        code, _ = _main(["--download-dir", os.path.join(ROOT, "mcp_server"), "--only", "mt"])
        self.assertEqual(code, 2)
        code, _ = _main(["--only", "mt"])
        self.assertEqual(code, 2)

    def test_empty_expected_hash_exits_1_and_prints_the_computed_value(self):
        """Why: a run can never pass with an unverified source."""
        with tiny_mt_env(self.tmp) as (ddir, out, _):
            digest = B.sha256_file(os.path.join(ddir, B.SOURCES["phylotree_rcrs"]["file"]))
            src = dict(B.SOURCES)
            src["phylotree_rcrs"] = dict(src["phylotree_rcrs"], sha256="")
            with mock.patch.object(B, "SOURCES", src):
                code, text = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
        self.assertEqual(code, 1)
        self.assertIn(digest, text)
        self.assertEqual(os.listdir(out), [])

    def test_record_hashes_exits_0_without_output(self):
        """Why: re-pinning a source must not write a bundle from an unreviewed file."""
        with tiny_mt_env(self.tmp) as (ddir, out, _):
            code, text = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out,
                                "--record-hashes"])
        self.assertEqual(code, 0)
        self.assertIn("no output written", text)
        self.assertEqual(os.listdir(out), [])

    def test_hash_mismatch_exits_1(self):
        """Why: a changed upstream file must be noticed, never silently rebuilt."""
        with tiny_mt_env(self.tmp) as (ddir, out, _):
            src = dict(B.SOURCES)
            src["phylotree_rcrs"] = dict(src["phylotree_rcrs"], sha256="0" * 64)
            with mock.patch.object(B, "SOURCES", src):
                code, text = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
        self.assertEqual(code, 1)
        self.assertIn("mismatch", text)

    def test_prefix_suffix_pins_are_enforced(self):
        """Why: research recorded some digests only as prefix...suffix; both ends count."""
        full = "f065040f8f416e2a8980024a1cd7d028fa5a76915709d5205bb2c0eafe7f6bfd"
        self.assertTrue(B.hash_matches("f065040f...7f6bfd", full))
        self.assertFalse(B.hash_matches("f065040f...7f6bfe", full))
        self.assertFalse(B.hash_matches("0065040f...7f6bfd", full))
        self.assertTrue(B.hash_matches(full, full))

    def test_inner_digest_check_rejects_other_tree_files(self):
        """Why: the zip could be repackaged; the tree and weights must be the researched ones."""
        with tiny_mt_env(self.tmp) as (ddir, out, _):
            with mock.patch.object(B, "MT_INNER_SHA256",
                                   {"tree.xml": "5490d375...d85b1", "weights.txt": "d0962699...ab92a"}):
                code, text = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
        self.assertEqual(code, 1)
        self.assertIn("tree.xml", text)

    def test_no_download_with_missing_file_exits_1_naming_it(self):
        """Why: reruns without --download read the retained downloads; a missing one must be
        named, and nothing written."""
        ddir, out = os.path.join(self.tmp, "empty"), os.path.join(self.tmp, "out")
        os.makedirs(out)
        code, text = _main(["--download-dir", ddir, "--only", "mt", "--out-dir", out])
        self.assertEqual(code, 1)
        self.assertIn(B.SOURCES["phylotree_rcrs"]["file"], text)
        self.assertEqual(os.listdir(out), [])

    def test_malformed_rule_rows_are_skipped_and_listed(self):
        """Why: the pinned rules.csv has rows with three fields or undefined tokens; they are
        skipped visibly rather than guessed."""
        rules, st, bad = B.parse_rules("error,expected\n302.1C,309.1C\n315.1CG, 316C,317.1C\n"
                                       "3106N 3107C,3107d\n")
        self.assertEqual(st["rows"], 3)
        self.assertEqual(st["used"], 1)
        self.assertEqual(len(bad), 2)


# ── build script: Y (tiny inputs) ─────────────────────────────────────────────────────
def _refseq(n, bases):
    s = bytearray(b"A" * n)
    for p, b in bases.items():
        s[p - 1] = ord(b)
    return bytes(s)


def _ytree(spec):
    """spec: [(name, parent_index, [[alias, ...], ...])] in preorder."""
    return [{"name": n, "parent": p, "snps": s} for n, p, s in spec]


def _tiny_y_inputs():
    """Root > A (3 markers, reference derived) > A1 (3, reference ancestral); root > B (3)."""
    tree = _ytree([
        ("Y-Adam", -1, []),
        ("A", 0, [["a1", "a1x"], ["a2"], ["a3"], ["a4"]]),
        ("A1", 1, [["b1"], ["b2"], ["b3"]]),
        ("B", 0, [["c1"], ["c2"], ["c3"]]),
    ])
    pos = {"a1x": 101, "a2": 102, "a3": 103, "a4": 104, "b1": 201, "b2": 202, "b3": 203,
           "c1": 301, "c2": 302, "c3": 303}
    yb = {n: [(p, p, "C", "T")] for n, p in pos.items()}
    ref = {101: "T", 102: "T", 103: "T", 104: "C",      # reference derived on A, but a4 ancestral
           201: "C", 202: "C", 203: "C", 301: "C", 302: "C", 303: "C"}
    branch = {p: {("C", "T")} for p in pos.values()}
    # D21: tier A also needs Poznik's global ancestral allele to agree on the polarity.
    anc = {p: "C" for p in pos.values()}
    return tree, yb, [[1, 1000]], branch, anc, _refseq(1000, ref)


_TINY_LIMITS = {"min_nodes": 1, "min_markers": 1, "max_bytes": 10 ** 9, "any_mask": True}


class BuildYTests(unittest.TestCase):
    def test_alias_join_uses_every_alias(self):
        """Why: YFull and YBrowse name one SNP differently (pitfall 8); a join on the first
        name only would lose markers."""
        bundle, rep = B.build_y(*_tiny_y_inputs(), limits=_TINY_LIMITS)
        names = {m["name"] for m in bundle["markers"]}
        self.assertIn("a1", names)                   # found through its alias a1x
        self.assertEqual(rep["drops"]["no_ybrowse_record"], 0)

    def test_mask_parse_converts_to_one_based_inclusive(self):
        """Why: BED is 0-based half-open; an off-by-one would admit or lose edge markers."""
        self.assertEqual(B.read_mask_bed("chrY\t2655000\t2674000\nchrY\t10\t20\n"),
                         [[11, 20], [2655001, 2674000]])
        self.assertTrue(B.in_mask(11, [[11, 20]]))
        self.assertFalse(B.in_mask(10, [[11, 20]]))
        self.assertTrue(B.in_mask(20, [[11, 20]]))

    def test_confirmation_tiers_and_disagreement(self):
        """Why: D3 ships a marker only when an independent open source agrees; a disagreeing
        Poznik branch row must never be rescued by the weaker tier B. D21: a branch row is
        read as confirming the *derived* allele only when Poznik's own global ancestral list
        agrees on the polarity - the branch files are unpolarized, so without that check the
        bundle claimed a confirmation Poznik never gave (42 markers had no ancestral allele
        at all)."""
        self.assertEqual(B._confirm(5, "C", "T", "C", {5: {("C", "T")}}, {5: "C"}),
                         ("poznik_branch", None))
        self.assertEqual(B._confirm(5, "C", "T", "C", {5: {("C", "T")}}, {}),
                         (None, "poznik_polarity_unconfirmed"))
        self.assertEqual(B._confirm(5, "C", "T", "C", {5: {("C", "T")}}, {5: "."}),
                         (None, "poznik_polarity_unconfirmed"))
        self.assertEqual(B._confirm(5, "C", "T", "C", {5: {("C", "T")}}, {5: "T"}),
                         (None, "poznik_polarity_unconfirmed"))
        self.assertEqual(B._confirm(5, "C", "T", "C", {}, {5: "C"}),
                         ("poznik_ancestral+reference", None))
        self.assertEqual(B._confirm(5, "C", "T", "C", {}, {5: "T"}), (None, "not_confirmed"))
        self.assertEqual(B._confirm(5, "C", "T", "C", {}, {}), (None, "not_confirmed"))
        self.assertEqual(B._confirm(5, "C", "T", "C", {5: {("T", "C")}}, {5: "C"}),
                         (None, "poznik_disagrees"))

    def test_incompatible_branch_rows_are_not_read(self):
        """Why: D21 - column 5 of snps.unpolarized.*.txt is "Dot (.) if compatible, otherwise
        x" and the README adds that root-split SNPs are assigned regardless of polarity, so an
        `x` row confirms nothing. Reading them put 295 markers in the shipped bundle on rows
        the source itself marks incompatible with its tree."""
        text = ("  3  100 C T .\n"            # compatible: read
                "  7  200 C T x\n"            # incompatible: not read at all
                "  9  300 G A .\n")
        rows, incompatible = B.read_poznik_branch_rows([text])
        self.assertEqual(incompatible, 1)
        self.assertEqual(rows, {100: {("C", "T")}, 300: {("G", "A")}})
        self.assertNotIn(200, rows)
        # an `x`-only position has no branch row, so tier B (reference base + Poznik's global
        # ancestral allele, both independent of the branch assignment) may still confirm it
        self.assertEqual(B._confirm(200, "C", "T", "C", rows, {200: "C"}),
                         ("poznik_ancestral+reference", None))

    def test_filters_count_their_drops(self):
        """Why: the hand-back reports how many markers each filter removed; counts must add
        up to what was dropped."""
        tree, yb, mask, branch, anc, ref = _tiny_y_inputs()
        tree[3]["snps"].append(["zz"])                        # no YBrowse record
        yb["n1"] = [(400, 400, "CT", "T")]                    # not an SNV
        tree[3]["snps"].append(["n1"])
        yb["o1"] = [(5000, 5000, "C", "T")]                   # outside mask
        tree[3]["snps"].append(["o1"])
        yb["u1"] = [(500, 500, "C", "T")]                     # unconfirmed (no Poznik row)
        tree[3]["snps"].append(["u1"])
        bundle, rep = B.build_y(tree, yb, mask, branch, anc, _refseq(6000, {
            101: "T", 102: "T", 103: "T", 104: "C", 500: "C"}), limits=_TINY_LIMITS)
        d = rep["drops"]
        self.assertEqual((d["no_ybrowse_record"], d["not_snv"], d["outside_mask"],
                          d["not_confirmed"]), (1, 1, 1, 1))

    def test_reference_path_inconsistent_marker_is_dropped(self):
        """Why: the reference sits on one lineage; a marker on that path where the reference
        shows the ancestral allele (the research's M173 case) would block every sample on
        the reference's lineage."""
        bundle, rep = B.build_y(*_tiny_y_inputs(), limits=_TINY_LIMITS)
        self.assertEqual(rep["drops"]["reference_path_inconsistent"], 1)
        self.assertNotIn(104, [m["pos"] for m in bundle["markers"]])
        self.assertEqual(rep["reference_placement"], "A")        # after the drop
        self.assertEqual(rep["reference_placement_in_bundle"], "A")

    def test_reference_walk_repairs_a_lone_anomaly_near_the_root(self):
        """Why: on the real data a single confirmed A0-T marker shows the reference
        ancestral; without the repair loop the walk stops at the root and no anomaly
        downstream is ever caught (plan.md Deviations)."""
        nodes = [{"name": "root", "parent": -1, "reportable": False, "markers": []},
                 {"name": "T", "parent": 0, "reportable": False, "markers": [1]},
                 {"name": "T1", "parent": 1, "reportable": True, "markers": [2, 3, 4]}]
        states = {1: "ancestral", 2: "derived", 3: "derived", 4: "derived"}
        self.assertIsNone(L.place_y(nodes, states)["result"])
        walk, repaired = B.reference_walk(nodes, states)
        self.assertEqual(nodes[walk["result"]]["name"], "T1")
        self.assertEqual(repaired, {1})

    def test_reference_as_sample_places_on_the_reference_node(self):
        """Why: the build uses the run-time place_y, so the reference's own placement is a
        direct check that build and runtime agree."""
        nodes = [{"name": "root", "parent": -1, "reportable": False, "markers": []},
                 {"name": "R", "parent": 0, "reportable": True, "markers": [1, 2, 3]},
                 {"name": "R1", "parent": 1, "reportable": True, "markers": [4, 5, 6]},
                 {"name": "Q", "parent": 0, "reportable": True, "markers": [7, 8, 9]}]
        st = {1: "derived", 2: "derived", 3: "derived", 4: "derived", 5: "derived",
              6: "derived", 7: "ancestral", 8: "ancestral", 9: "ancestral"}
        walk, _ = B.reference_walk(nodes, st)
        self.assertEqual(nodes[walk["result"]]["name"], "R1")

    def test_minimums_exit_with_real_constants(self):
        """Why: a thin bundle must not ship as if it were a result (unbuildable path)."""
        with self.assertRaises(B.BuildError):
            B.build_y(*_tiny_y_inputs(), limits={"any_mask": True})

    def test_size_pruning_removes_thinnest_leaves_first(self):
        """Why: over the size cap the spec prunes whole reportable leaves, fewest markers
        first, and records how many."""
        tree, yb, mask, branch, anc, ref = _tiny_y_inputs()
        tree[3]["snps"].append(["c4"])                 # B gets 4 markers, A1 keeps 3
        yb["c4"] = [(304, 304, "C", "T")]
        branch[304], anc[304] = {("C", "T")}, "C"
        ref = bytearray(ref)
        ref[303] = ord("C")
        full, _ = B.build_y(tree, yb, mask, branch, anc, ref, limits=_TINY_LIMITS)
        bare = {k: v for k, v in full.items() if k != "provenance"}   # what the build measures
        size = len(B.dumps(bare)) + B.Y_PROVENANCE_RESERVE
        bundle, rep = B.build_y(tree, yb, mask, branch, anc, ref,
                                limits=dict(_TINY_LIMITS, max_bytes=size - 50))
        self.assertEqual(rep["size_pruned"], 1)
        self.assertNotIn("A1", [n["name"] for n in bundle["nodes"]])
        self.assertIn("B", [n["name"] for n in bundle["nodes"]])
        with self.assertRaises(B.BuildError):            # pruning would cross the minimum
            B.build_y(tree, yb, mask, branch, anc, ref,
                      limits=dict(_TINY_LIMITS, max_bytes=size - 50, min_nodes=3))

    def test_build_y_is_byte_identical(self):
        """Why: same inputs must give the same checked-in bytes."""
        a, _ = B.build_y(*_tiny_y_inputs(), limits=_TINY_LIMITS)
        b, _ = B.build_y(*_tiny_y_inputs(), limits=_TINY_LIMITS)
        self.assertEqual(B.dumps(a), B.dumps(b))

    def test_yfull_reader_rejects_bad_shapes_but_keeps_empty_defaults(self):
        """Why: a bad source must use the build failure path before emitting a partial tree."""
        for data, reason in [
            (None, "node 0 is not an object"),
            ({"id": 2}, "node 0 has invalid id or snps"),
            ({"snps": ["a"]}, "node 0 has invalid id or snps"),
            ({"children": "abc"}, "node 0 has invalid children"),
            ({"children": [{}, None]}, "node 2 is not an object"),
        ]:
            with self.subTest(data=data), self.assertRaisesRegex(B.BuildError, reason):
                B.read_yfull_tree(data)
        for root in ({}, {"id": None, "snps": None, "children": None}):
            self.assertEqual(B.read_yfull_tree(root), _ytree([("Y-Adam", -1, [])]))

    def test_poznik_expected_members_must_be_files(self):
        """Why: a matching directory name cannot supply a branch or ancestral allele."""
        branch = "snps.unpolarized.a.txt"
        ancestral = "snps.global.ancestral.alleles.txt"
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "input.tar.gz")
            for directory in (None, branch, ancestral):
                with tarfile.open(path, "w:gz") as archive:
                    for name, body in [(branch, b"3 100 C T ."), (ancestral, b"100 C")]:
                        member = tarfile.TarInfo(name)
                        if name == directory:
                            member.type = tarfile.DIRTYPE
                            archive.addfile(member)
                        else:
                            member.size = len(body)
                            archive.addfile(member, io.BytesIO(body))
                if directory is None:
                    self.assertEqual(B.read_poznik_tar(path), (["3 100 C T ."], "100 C"))
                else:
                    with self.subTest(name=directory), self.assertRaisesRegex(
                            B.BuildError, re.escape(directory) + " is not a readable file"):
                        B.read_poznik_tar(path)

    def test_yfull_version_is_measured(self):
        """Why: the YFull tree updates monthly; the recorded version must be the file's."""
        self.assertEqual(B.check_yfull_version("14.06.0\n"), "14.06.0")
        with self.assertRaises(B.BuildError):
            B.check_yfull_version("14.07.0")

    def test_yfull_reader_names_the_root_and_splits_aliases(self):
        """Why: aliases are `/`-separated and entries comma-separated in YFull's JSON."""
        nodes = B.read_yfull_tree({"id": "", "snps": "", "children": [
            {"id": "A0-T", "snps": "M1/P2, M3", "children": []}]})
        self.assertEqual(nodes[0]["name"], "Y-Adam")
        self.assertEqual(nodes[1]["snps"], [["M1", "P2"], ["M3"]])


# ── pure Y placement ──────────────────────────────────────────────────────────────────
def _pn(name, parent, reportable, markers):
    return {"name": name, "parent": parent, "reportable": reportable, "markers": markers}


class PlaceYTests(unittest.TestCase):
    NODES = [_pn("root", -1, False, []),
             _pn("A", 0, True, ["a1", "a2", "a3"]),
             _pn("Z", 1, False, []),                       # zero markers
             _pn("A1", 2, True, ["b1", "b2", "b3"]),
             _pn("T", 3, False, ["t1"]),                    # thin
             _pn("A1a", 4, True, ["c1", "c2", "c3"]),
             _pn("X", 0, True, ["x1", "x2", "x3"])]

    def test_deepest_reportable_node_is_reported(self):
        """Why: the answer is the deepest well-supported node, never a thin one."""
        st = {k: "derived" for k in ("a1", "a2", "a3", "b1", "b2", "b3", "t1", "c1", "c2")}
        r = L.place_y(self.NODES, st)
        self.assertEqual(self.NODES[r["result"]]["name"], "A1a")

    def test_look_through_zero_marker_and_all_no_call_nodes(self):
        """Why: a deeper node below a node with no observed marker must stay reachable."""
        st = {k: "derived" for k in ("a1", "a2", "b1", "b2", "c1", "c2")}   # t1 missing
        r = L.place_y(self.NODES, st)
        self.assertEqual(self.NODES[r["result"]]["name"], "A1a")
        self.assertIn(2, r["walked_path"])          # the zero-marker node is walked through
        self.assertIn(4, r["walked_path"])

    def test_thin_node_is_never_reported(self):
        """Why: D4 caps the answer at nodes with at least three markers."""
        nodes = [_pn("root", -1, False, []), _pn("A", 0, True, ["a1", "a2", "a3"]),
                 _pn("T", 1, False, ["t1", "t2"])]
        r = L.place_y(nodes, {"a1": "derived", "a2": "derived", "t1": "derived", "t2": "derived"})
        self.assertEqual(nodes[r["result"]]["name"], "A")

    def test_dead_end_child_stops_the_walk(self):
        """Why: a child with more ancestral than derived calls is not this lineage."""
        st = {"a1": "derived", "a2": "derived", "b1": "ancestral", "b2": "ancestral",
              "b3": "derived", "c1": "derived", "c2": "derived"}
        r = L.place_y(self.NODES, st)
        self.assertEqual(self.NODES[r["result"]]["name"], "A")
        self.assertNotIn(3, r["walked_path"])

    def test_single_ancestral_call_blocks_the_result_node(self):
        """Why: a result needs a == 0 (Y_MAX_ANCESTRAL) on the node itself."""
        st = {"a1": "derived", "a2": "derived", "b1": "derived", "b2": "derived",
              "b3": "derived", "c1": "derived", "c2": "derived", "c3": "ancestral"}
        r = L.place_y(self.NODES, st)
        self.assertEqual(self.NODES[r["result"]]["name"], "A1")


# ── maternal line (shipped tree) ──────────────────────────────────────────────────────
class MaternalTests(_Base):
    def test_conflicting_maternal_calls_do_not_support_a_mutation(self):
        tree = _mt()
        observed = _mrow(8860, "A", "G", "1")
        for alt, gt, usable in [("G", "0/0", False), ("G", "0/1", False),
                                ("C", "1", False), ("G", "1/1", True),
                                ("C", "0", True), ("<NON_REF>", "0/0", True),
                                ("<NON_REF>", "0/1", False)]:
            for rows in permutations([observed, _mrow(8860, "A", alt, gt)]):
                with self.subTest(rows=rows):
                    result = L.maternal_from_rows(rows, tree)
                    self.assertEqual(result.profile.used, int(usable))
                    self.assertEqual("8860G" in result.supporting, usable)
                    if not usable:
                        self.assertFalse(result.available)

    def test_disputed_mutation_cannot_favor_the_reference_branch(self):
        tree = self._mini_tree([["H2a2a1", -1, []], ["A", 0, ["100G"]], ["A1", 1, ["200T"]]],
                               {"100G": 5.0, "200T": 5.0})
        shared = _mrow(100, "A", "G")
        mutation = _mrow(200, "A", "T")
        self.assertEqual(L.maternal_from_rows([shared], tree).haplogroup, "A")
        self.assertEqual(L.maternal_from_rows([shared, mutation], tree).haplogroup, "A1")
        for gt in ("1/1", "0/1"):
            for rows in permutations([shared, _mrow(200, "A", "T", gt), _mrow(200, "A", "T", "0/0")]):
                result = L.maternal_from_rows(rows, tree)
                self.assertFalse(result.available)
                self.assertIn("Conflicting", result.reason)
                self.assertEqual(result.profile.used, 1)
                self.assertIsNone(result.haplogroup)
        # A filtered row, an unweighted mutation or an ignored hotspot cannot
        # suppress a placement that rests on independent evidence.
        for extra in [[_mrow(200, "A", "T", "0/0", filt="q10")],
                      [_mrow(300, "A", "G"), _mrow(300, "A", "G", "0/0")],
                      [_mrow(16519, "A", "C"), _mrow(16519, "A", "C", "0/0")]]:
            result = L.maternal_from_rows([shared, mutation, *extra], tree)
            self.assertEqual(result.haplogroup, "A1")

    def test_empty_profile_scores_rcrs_root_but_section_never_does(self):
        """Why: the rCRS is H2a2a1, so an empty call set scores H2a2a1 at 0.5; reporting that
        for a genome with no chrM rows would invent a haplogroup."""
        t = _mt()
        top, score = L.score_profile(set(), t)[0]
        self.assertEqual((t.names[top], score), ("H2a2a1", 0.5))
        self.genome([("1", 100, "A", "G", "0/1")])
        with closing(config.connect_ro("genome")) as gn:
            sec = L._section_maternal(
                gn, L._Ctx(population=None, fun_ctx=genome_context.GenotypeContext()))
        self.assertFalse(sec.available)
        self.assertIsNone(sec.haplogroup)
        self.assertIn("no mitochondrial", sec.reason)
        self.assertIsNone(sec.profile)

    def test_unweighted_mutation_alone_cannot_name_the_reference_lineage(self):
        # A nonempty profile can carry exactly as much evidence as an empty one.
        tree = _mt()
        self.assertNotIn("1A", tree.weights)
        out = L.maternal_from_rows([_mrow(1, "G", "A")], tree)
        self.assertFalse(out.available)
        self.assertIn("weighted", out.reason)
        self.assertEqual(out.profile.used, 1)
        self.assertEqual(out.path, [])
        self.assertIsNone(out.haplogroup)
        self.assertIsNone(out.runner_up)
        self.assertIsNone(out.confidence)

    def test_weighted_marker_must_support_the_winning_node(self):
        # A weighted mutation outside the winning node cannot rescue a match
        # that consists entirely of unweighted mutations.
        tree = self._mini_tree([["H2a2a1", -1, []], ["U", 0, ["100G"]],
                                ["V", 0, ["200T"]]], {"200T": 5.0, "300G": 4.0})
        out = L.maternal_from_rows([_mrow(100, "A", "G"), _mrow(300, "A", "G")], tree)
        self.assertFalse(out.available)
        self.assertIsNone(out.haplogroup)
        supported = L.maternal_from_rows([_mrow(200, "A", "T")], tree)
        self.assertEqual(supported.haplogroup, "V")

    HAPLOGROUPS = ("H1", "U5a1", "L0a1", "B4", "A2", "J1c", "K1a", "T2b")

    def test_synthetic_profiles_classify_to_their_haplogroup(self):
        """Why: a profile equal to a node's expected set must place on that node, across the
        tree (H, U, L0, B, A, J, K, T), and the row conversion must round-trip."""
        t = _mt()
        for h in self.HAPLOGROUPS:
            E = _expected(t, h)
            rows = _rows_from_tokens(E, t.rcrs)
            self.assertIsNotNone(rows, h)
            sec, profile, *_ = L._mt_profile(rows, t)
            self.assertIsNone(sec, h)
            self.assertEqual(profile, set(E), h)               # round trip
            self.assertEqual(L.normalise_profile(list(E), t)[0], set(E), h)   # rules stable
            out = L.maternal_from_rows(rows, t)
            self.assertTrue(out.available, h)
            self.assertEqual(out.haplogroup, h)
            self.assertEqual(out.score, 1.0)
            self.assertEqual(out.path[0], "H2a2a1")
            self.assertEqual(out.path[-1], h)
            self.assertEqual(out.tree, "PhyloTree Build 17.3")

    def test_left_aligned_insertion_is_converted_then_dropped_as_hotspot(self):
        """Why: DeepVariant writes `302 A AC`; it is 309.1C after the rules and a hotspot,
        so it must neither change the result nor appear as a private mutation."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "H1"), t.rcrs)
        out = L.maternal_from_rows(rows + [_mrow(302, "A", "AC")], t)
        self.assertEqual(out.haplogroup, "H1")
        self.assertEqual(out.profile.ignored_positions, 1)
        self.assertFalse([m for m in out.private_mutations if _tok_pos(m) in (302, 309)])

    def test_rules_step_changes_the_result_for_a_non_hotspot_insertion(self):
        """Why: VCF indels are left-aligned and PhyloTree's are not; without the rules a
        haplogroup defined by such an insertion (2156.1A on H3at1) would be missed."""
        t = _mt()
        E = set(_expected(t, "H3at1"))
        self.assertIn("2156.1A", E)
        rows = _rows_from_tokens(E - {"2156.1A"}, t.rcrs)
        rows.append(_mrow(2150, t.rcrs[2149], t.rcrs[2149] + "A"))   # rule source 2150.1A
        out = L.maternal_from_rows(rows, t)
        self.assertEqual((out.haplogroup, out.score), ("H3at1", 1.0))
        self.assertNotIn("2156.1A", out.missing_expected)
        no_rules = L._MtTree(**{**t.__dict__, "rules": []})
        bare = L.maternal_from_rows(rows, no_rules)
        self.assertIn("2156.1A", bare.missing_expected)
        self.assertIn("2150.1A", bare.private_mutations)
        self.assertLess(bare.score, out.score)

    def test_hotspot_noise_does_not_change_the_haplogroup(self):
        """Why: 309.1C, 315.1C, 16519C and calls at 3107 are unreliable; they are dropped
        and counted, never scored."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "U5a1"), t.rcrs)
        noise = [_mrow(302, "A", "AC"), _mrow(310, "T", "TC"), _mrow(16519, "T", "C"),
                 _mrow(3107, "N", "C")]
        out = L.maternal_from_rows(rows + noise, t)
        self.assertEqual(out.haplogroup, "U5a1")
        self.assertEqual(out.profile.ignored_positions, 4)
        self.assertEqual(out.score, 1.0)

    def test_compound_insertions_at_hotspots_leave_no_residue(self):
        """Why: `513 G GCA`, `524 C CAC` and `302 A ACC` expand to per-base tokens whose rule
        targets are hotspots in full; no half may survive as a private mutation. (The spec's
        example row `524 A AAC` has a REF that is not the rCRS base at 524, which is C; the
        equivalent valid row is used.)"""
        t = _mt()
        self.assertEqual((t.rcrs[512], t.rcrs[523], t.rcrs[301]), ("G", "C", "A"))
        rows = _rows_from_tokens(_expected(t, "H1"), t.rcrs)
        out = L.maternal_from_rows(rows + [_mrow(513, "G", "GCA"), _mrow(524, "C", "CAC"),
                                           _mrow(302, "A", "ACC")], t)
        self.assertEqual(out.haplogroup, "H1")
        self.assertFalse([m for m in out.private_mutations
                          if _tok_pos(m) in (302, 309, 513, 524, 16193)])
        # 302.1C 302.2C -> 309.1C 309.2C; both 524 forms -> the same 524.1A 524.2C pair
        self.assertEqual(out.profile.ignored_positions, 4)

    def test_missing_expected_and_private_mutation(self):
        """Why: a missing expected mutation keeps the haplogroup with a lower score, and an
        extra one is listed as private; both are what a user needs to judge the call."""
        t = _mt()
        E = set(_expected(t, "J1c"))
        gone = max(E, key=lambda x: t.weights.get(x, 0))
        rows = _rows_from_tokens(E - {gone}, t.rcrs)
        private_pos = next(p for p in range(5000, 6000)
                           if not any(_tok_pos(x) == p for x in E)
                           and all(f"{p}{b}" not in t.weights for b in "ACGT"))
        alt = "G" if t.rcrs[private_pos - 1] != "G" else "T"
        rows.append(_mrow(private_pos, t.rcrs[private_pos - 1], alt))
        out = L.maternal_from_rows(rows, t)
        self.assertEqual(out.haplogroup, "J1c")
        self.assertIn(gone, out.missing_expected)
        self.assertIn(f"{private_pos}{alt}", out.private_mutations)
        self.assertLess(out.score, 1.0)

    def test_back_mutation_path_on_the_l0_line(self):
        """Why: `263G!` on the way to L0 means L0 carries the rCRS base at 263; treating `!`
        as a new mutation would make every L0 profile miss it."""
        t = _mt()
        self.assertIn("263G", _expected(t, "H1"))
        nodes = json.loads(_read(SHIPPED_MT))["nodes"]
        self.assertIn("263G!", next(n[2] for n in nodes if n[0] == "L0"))
        self.assertNotIn("263G", _expected(t, "L0d1"))      # reverted at L0, not re-added
        self.assertIn("263G", _expected(t, "L0a1"))         # re-added at L0a'b'f'g
        for h in ("L0d1", "L0a1"):
            rows = _rows_from_tokens(_expected(t, h), t.rcrs)
            self.assertEqual(L.maternal_from_rows(rows, t).haplogroup, h)

    def test_heterozygous_call_is_excluded_listed_and_counted(self):
        """Why: a 0/1 chrM call may be heteroplasmy or nuclear look-alike reads (D2); it must
        not enter the score, and the user must see it."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "H1"), t.rcrs)
        het = _mrow(16311, "T", "C", "0/1")
        out = L.maternal_from_rows(rows + [het], t)
        self.assertEqual(out.profile.heterozygous_excluded, 1)
        self.assertEqual([u.position for u in out.uncertain_heterozygous], [16311])
        self.assertNotIn("16311C", out.private_mutations)
        hom = L.maternal_from_rows(rows + [_mrow(16311, "T", "C", "1/1")], t)
        self.assertNotEqual((hom.score, hom.haplogroup), (out.score, out.haplogroup))

    def test_multi_allelic_genotypes(self):
        """Why: `1/2` on an unsplit row is uncertain; an index beyond the ALT list cannot be
        read and is counted, never guessed."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "H1"), t.rcrs)
        rows = [r for r in rows if r["pos"] != 8860]
        out = L.maternal_from_rows(rows + [_mrow(8860, "A", "A,G", "1/2")], t)
        self.assertEqual([u.position for u in out.uncertain_heterozygous], [8860])
        out = L.maternal_from_rows(rows + [_mrow(8860, "A", "G", "1/2"),
                                           _mrow(8860, "A", "G", "2/2")], t)
        self.assertEqual(out.profile.skipped_unparseable, 2)
        self.assertEqual(out.uncertain_heterozygous, [])
        self.assertIn("8860G", out.missing_expected)

    def test_unsupported_ploidy_cannot_supply_a_maternal_marker(self):
        tree = _mt()
        rows = [r for r in _rows_from_tokens(_expected(tree, "H1"), tree.rcrs)
                if r["pos"] != 8860]
        for gt in ("1/1/1", "1|1|1", "0/1/1", "-1/-1"):
            with self.subTest(gt=gt):
                out = L.maternal_from_rows(rows + [_mrow(8860, "A", "G", gt)], tree)
                self.assertEqual(out.profile.skipped_unparseable, 1)
                self.assertIn("8860G", out.missing_expected)
        haploid = L.maternal_from_rows(rows + [_mrow(8860, "A", "G", "1")], tree)
        self.assertIn("8860G", haploid.supporting)

    def test_truncated_lists_state_the_total(self):
        """Why: a cut list must never be silent (Rule 11)."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "H1"), t.rcrs)
        extra = [p for p in range(1, 16570) if all(f"{p}{b}" not in t.weights for b in "ACGT")
                 and p not in (3107,)][:60]
        for p in extra:
            rows.append(_mrow(p, t.rcrs[p - 1], "G" if t.rcrs[p - 1] != "G" else "T"))
        out = L.maternal_from_rows(rows, t)
        self.assertEqual(len(out.private_mutations), L.MT_LIST_MAX)
        self.assertGreaterEqual(out.private_mutations_total, 60)
        self.assertTrue(any(f"showing 50 of {out.private_mutations_total}" in c
                            for c in out.caveats))

    def test_missing_expected_truncation(self):
        """Why: same guarantee for the missing-expected list (miniature tree)."""
        polys = [f"{p}G" for p in range(1000, 1060)]
        tree = self._mini_tree([["H2a2a1", -1, []], ["A", 0, polys]],
                               {t: 1.0 for t in polys})
        out = L.maternal_from_rows([_mrow(1000, "A", "G")], tree)
        self.assertEqual(out.haplogroup, "A")
        self.assertEqual(len(out.missing_expected), 50)
        self.assertEqual(out.missing_expected_total, 59)
        self.assertTrue(any("showing 50 of 59" in c for c in out.caveats))

    def test_all_rows_failing_filter_has_its_own_reason(self):
        """Why: 'failed the filter' and 'nothing usable' are different findings."""
        t = _mt()
        out = L.maternal_from_rows([_mrow(73, "A", "G", filt="LowQual")] * 3, t)
        self.assertFalse(out.available)
        self.assertIn("failed the quality filter", out.reason)
        self.assertEqual(out.profile.failed_filter, 3)
        self.assertEqual(out.tree, "PhyloTree Build 17.3")

    def test_out_of_range_positions_are_mismatches_and_n_excludes_filtered_rows(self):
        """Why: pos 16570 (hg19 chrM) or 0 must not crash; and the mismatch fraction is over
        the rows actually used."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "L0a1"), t.rcrs)       # ~80 rows: 2 < 10%
        rows += [_mrow(16570, "A", "G"), _mrow(0, "A", "G")]
        out = L.maternal_from_rows(rows, t)
        self.assertTrue(out.available)
        self.assertEqual(out.profile.unconvertible, 2)
        self.assertTrue(any("did not match the rCRS" in c for c in out.caveats))
        few = _rows_from_tokens({"263G", "750G", "1438G", "4769G", "8860G"}, t.rcrs)
        few += [_mrow(16570, "A", "G")] + [_mrow(73, "A", "G", filt="q10")] * 20
        out = L.maternal_from_rows(few, t)
        self.assertFalse(out.available)              # 1 of 6 kept rows > 10%
        self.assertIn("positions beyond 16,569", out.reason)

    def test_hg19_shifted_chrm_is_refused(self):
        """Why: on the 16,571-bp hg19 chrM every position after ~310 is shifted; a haplogroup
        from it would be wrong."""
        t = _mt()
        rows = []
        for p in range(400, 16000, 400):
            wrong = next(b for b in "ACGT" if b != t.rcrs[p - 1])
            rows.append(_mrow(p, wrong, t.rcrs[p - 1]))
        out = L.maternal_from_rows(rows, t)
        self.assertFalse(out.available)
        self.assertIn("rCRS", out.reason)
        self.assertIsNone(out.haplogroup)
        self.assertEqual(out.uncertain_heterozygous, [])

    def test_one_or_two_mismatches_are_tolerated(self):
        """Why: a stray row with an odd REF should not void a good profile."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "K1a"), t.rcrs)
        for p in (5000, 6000):
            rows.append(_mrow(p, next(b for b in "ACGT" if b != t.rcrs[p - 1]), "A"))
        out = L.maternal_from_rows(rows, t)
        self.assertEqual(out.haplogroup, "K1a")
        self.assertEqual(out.profile.unconvertible, 2)

    def _mini_tree(self, nodes, weights, rules=None):
        bundle = {"schema_version": 1, "kind": "mtdna", "tree_name": "mini",
                  "rcrs": "A" * 3106 + "N" + "A" * (16569 - 3107), "insertion_form": "per_base",
                  "ignored": ["16519C"], "ignored_positions": [3107], "rules": rules or [],
                  "weights": weights, "nodes": nodes}
        L._MT_PATH = self.write("mt.json", bundle)
        L._reset_caches()
        t = L._load_mt()
        self.assertNotIsInstance(t, str, t)
        return t

    def test_tie_break_prefers_the_deeper_node(self):
        """Why: a child that adds only unweighted mutations ties with its parent; the deeper
        node is the more specific answer (HaploGrep's rule as researched)."""
        t = self._mini_tree([["H2a2a1", -1, []], ["A", 0, ["100G"]], ["A1", 1, ["200T"]]],
                            {"100G": 5.0})
        ranked = L.score_profile({"100G"}, t)
        self.assertEqual(t.names[ranked[0][0]], "A1")
        self.assertEqual(ranked[0][1], ranked[1][1])

    def test_runner_up_is_not_an_ancestor_or_descendant(self):
        """Why: an ancestor always scores close, which would make the gap meaningless."""
        t = self._mini_tree([["H2a2a1", -1, []], ["A", 0, ["100G"]], ["A1", 1, ["101G"]],
                             ["A1a", 2, ["102G"]], ["B", 0, ["100G", "300T"]]],
                            {"100G": 5.0, "101G": 5.0, "102G": 5.0, "300T": 5.0})
        out = L.maternal_from_rows([_mrow(100, "A", "G"), _mrow(101, "A", "G")], t)
        self.assertEqual(out.haplogroup, "A1")
        self.assertEqual(out.runner_up.haplogroup, "B")

    def test_confidence_band_boundaries(self):
        """Why: the bands are unvalidated heuristics derived from HaploGrep's quality bands,
        and the spec documents where their edges are. D23: feeding the constants back in as
        their own inputs (what this test did) cannot fail when an edge moves, so the edges are
        written out and the constants checked against them."""
        self.assertEqual((L.MT_SCORE_LOW, L.MT_SCORE_HIGH, L.MT_GAP_MIN), (0.80, 0.90, 0.02))
        self.assertEqual(L.mt_confidence(0.79, 0.5), "low")
        self.assertEqual(L.mt_confidence(0.80, 0.5), "moderate")
        self.assertEqual(L.mt_confidence(0.90, 0.02), "high")
        self.assertEqual(L.mt_confidence(0.90, 0.01), "moderate")
        self.assertEqual(L.mt_confidence(0.95, 0.019), "moderate")

    def test_all_heterozygous_genome_is_unavailable_with_its_evidence(self):
        """Why: the empty-profile case is most often all-heterozygous; the list explains it."""
        t = _mt()
        out = L.maternal_from_rows([_mrow(73, "A", "G", "0/1"), _mrow(263, "A", "G", "0/1")], t)
        self.assertFalse(out.available)
        self.assertEqual(len(out.uncertain_heterozygous), 2)
        self.assertEqual(out.profile.heterozygous_excluded, 2)
        self.assertIn("all heterozygous", out.reason)

    def test_back_mutation_suffixes_in_the_loader(self):
        """Why: `X!!` re-adds a reverted mutation (and is a no-op when X is present); any
        other suffix is undefined and must invalidate the bundle, not crash."""
        t = self._mini_tree([["H2a2a1", -1, []], ["A", 0, ["100G"]], ["A1", 1, ["100G!"]],
                             ["A1a", 2, ["100G!!"]], ["A2", 1, ["100G!!"]]], {"100G": 5.0})
        self.assertIn("100G", _expected(t, "A1a"))
        self.assertNotIn("100G", _expected(t, "A1"))
        self.assertEqual(_expected(t, "A2"), frozenset({"100G"}))
        for bad in ("100G!!!", "100G!?"):
            L._MT_PATH = self.write("bad.json", {**json.loads(_read(L._MT_PATH)),
                                                 "nodes": [["H2a2a1", -1, []], ["A", 0, ["100G"]],
                                                           ["A1", 1, [bad]]]})
            L._reset_caches()
            self.assertIsInstance(L._load_mt(), str, bad)

    def test_loader_rejects_bad_bundles_without_raising(self):
        """Why: a broken data file is a section reason, never a crash or an import error."""
        base = {"schema_version": 1, "kind": "mtdna", "tree_name": "mini",
                "rcrs": "A" * 3106 + "N" + "A" * (16569 - 3107), "insertion_form": "per_base",
                "ignored": ["16519C"], "ignored_positions": [3107], "rules": [],
                "weights": {"100G": 2.0}, "nodes": [["H2a2a1", -1, []], ["A", 0, ["100G"]]]}
        bad_cases = ["{not json", {**base, "insertion_form": "compound"},
                     {**base, "nodes": [["H2a2a1", -1, []], ["A", 0, ["16519C"]]]},
                     {**base, "nodes": [["H2a2a1", -1, []], ["A", 0, ["3107C"]]]},
                     {**base, "nodes": [["H2a2a1", -1, []], ["A", 0, ["200T!"]]]},
                     {**base, "nodes": [["H2a2a1", -1, []], ["A", 0, ["302.1CC"]]]},
                     {**base, "weights": {"100G": 11.0}}, {**base, "rcrs": "ACGT"}]
        for case in bad_cases:
            L._MT_PATH = self.write("bad.json", case)
            L._reset_caches()
            self.assertIsInstance(L._load_mt(), str, str(case)[:80])
        L._MT_PATH = os.path.join(self.tmp, "absent.json")
        L._reset_caches()
        self.genome([("chrM", 73, "A", "G", "1/1")])
        out = self.tool()
        self.assertFalse(out.maternal.available)
        self.assertIn("not available", out.maternal.reason)

    def test_unverified_reference_caps_confidence_at_low(self):
        """Why: D20 - on an upload that is not whole-genome-like and has no coverage track,
        every chrM position with no stored row is read as the rCRS base because there is no
        alternative, but nothing says it was tested. `H2a2` at score 1.0 and `high` from three
        rows is not a result anyone should act on, so the band is capped and the caveat says
        why. The same honesty rule the Y section already applies (D5)."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "H1"), t.rcrs)
        tuples = [("chrM", r["pos"], r["ref"], r["alt"], r["gt"]) for r in rows]
        self.genome(tuples)                                   # chip-like: 50-odd rows
        thin = self.tool().maternal
        self.assertEqual((thin.haplogroup, thin.score), ("H1", 1.0))
        self.assertEqual(thin.confidence, "low")
        self.assertTrue(any("capped at low" in c for c in thin.caveats), thin.caveats)
        self.assertEqual(L.mt_confidence(thin.score, 1.0), "high")   # the band it would get
        # the same calls on whole-genome-like data keep the scored band
        self.genome(tuples, name="wgs.db", total_variants=2_000_000, autosomes=True)
        wgs = self.tool().maternal
        self.assertEqual(wgs.confidence, "high")
        self.assertFalse([c for c in wgs.caveats if "capped at low" in c])
        # a coverage track is also evidence that the genome was read
        self.genome(tuples, name="track.db",
                    callable=[("chrM", 1, 16569, "callable")])
        tracked = self.tool().maternal
        self.assertEqual(tracked.confidence, "high")
        self.assertFalse([c for c in tracked.caveats if "capped at low" in c])

    def test_whole_genome_signal_cannot_override_contradictory_chrM_coverage(self):
        tree = _mt()
        rows = _rows_from_tokens(_expected(tree, "H1"), tree.rcrs)
        calls = [("chrM", r["pos"], r["ref"], r["alt"], r["gt"]) for r in rows]
        # 10 is a weighted marker on a competing branch, absent from H1.
        # 1 is unscored. Silence there has no bearing on the placement.
        for track, confidence in [
                ([("MT", 1, 16569, "no_coverage")], "low"),
                ([("chrM", 10, 10, "low_coverage")], "low"),
                ([("M", 10, 10, "filtered")], "low"),
                ([("chrMT", 1, 1, "no_coverage")], "high"),
                ([("chr1", 1, 16569, "no_coverage")], "high"),
                ([("MT", 1, 16569, "callable")], "high")]:
            with self.subTest(track=track):
                self.genome(calls, autosomes=True, total_variants=2_000_000, callable=track)
                out = self.tool().maternal
                self.assertEqual((out.haplogroup, out.score), ("H1", 1.0))
                self.assertEqual(out.confidence, confidence)
                self.assertEqual(L.MT_UNVERIFIED_REFERENCE_CAVEAT in out.caveats,
                                 confidence == "low")

    def test_section_reads_prefixed_and_unprefixed_contigs(self):
        """Why: production stores `chrM`; fixtures and other uploads use `MT` or `M`."""
        t = _mt()
        rows = _rows_from_tokens(_expected(t, "T2b"), t.rcrs)
        tuples = [("MT" if i % 2 else "chrM", r["pos"], r["ref"], r["alt"], r["gt"])
                  for i, r in enumerate(rows)]
        self.genome(tuples)
        out = self.tool()
        self.assertEqual(out.maternal.haplogroup, "T2b")


# ── HaploGrep's own published test profiles ───────────────────────────────────────────
# Source: HaploGrep test suites, all full-range (1-16569) profiles with an asserted
# haplogroup on PhyloTree 17 (rCRS):
#   - genepi/haplogrep-core (Apache-2.0), tests/general/HaplogroupTest.java: 19 distinct
#     profiles (most asserted with Hamming ranking, H+16129 also with Kulczynski; the
#     duplicate H_152 profile equals the H2a one; Europe52 is control-region only and
#     excluded);
#   - genepi/haplogrep3 (MIT), test-data/hsd/H100.hsd with test-data/expected/H100/H100.txt
#     (Kulczynski, phylotree-rcrs@17.0, quality 0.8356).
# Tokens are kept as written in the source (HSD form); the helper below only converts the
# HSD-specific spellings, everything else goes through the module's own token functions.
HAPLOGREP_PROFILES = [
    ("K1a+150", "150T 497T 16093C 1189C 10398G 10550G 11299C 14798C 16224C 16311C 9055A 14167T 3480G 9698C 1811G 11467G 12308G 12372A 73G 11719A 14766T 2706G 7028T 1438G 4769G 750G 8860G 15326G 263G"),
    ("K1a24", "15625A 150T 497T 16093C 1189C 10398G 10550G 11299C 14798C 16224C 16311C 9055A 14167T 3480G 9698C 1811G 11467G 12308G 12372A 73G 11719A 14766T 2706G 7028T 1438G 4769G 750G 8860G 15326G 263G"),
    ("K1a30", "15650A 150T 497T 16093C 1189C 10398G 10550G 11299C 14798C 16224C 16311C 9055A 14167T 3480G 9698C 1811G 11467G 12308G 12372A 73G 11719A 14766T 2706G 7028T 1438G 4769G 750G 8860G 15326G 263G"),
    ("H2a", "263G 8860G 15326G 750G"),
    ("H+16291", "16291T 1438G 4769G 750G 8860G 15326G 263G"),
    ("H+13708", "13708A 1438G 4769G 750G 8860G 15326G 263G"),
    ("H+152", "152C 1438G 4769G 750G 8860G 15326G 263G"),
    ("H+195", "195C 1438G 4769G 750G 8860G 15326G 263G"),
    ("H+195+146", "146C 195C 1438G 4769G 750G 8860G 15326G 263G"),
    ("H+16129", "16129A 1438G 4769G 750G 8860G 15326G 263G"),
    ("H", "263G 8860G 15326G 750G 4769G 1438G"),
    ("HV", "263G 8860G 15326G 750G 4769G 1438G 2706G 7028T"),
    ("R0", "263G 8860G 15326G 750G 4769G 1438G 2706G 7028T 14766T"),
    ("L5a1a", "73G 152C 182T 189G 195C 247A 263G 315.1C 455.1T 455.2T 455.3C 522del 523del 709A 750G 769A 825A 851G 930A 1018A 1438G 1822C 2706G 3423C 3594T 4104G 4496T 4769G 5004C 5111T 5147A 5656G 6182A 6297C 7028T 256T 7424G 7521A 7873T 7972G 8155A 8188G 8582T 8655T 8701G 8754T 8860G 9305A 9329A 9540C 9899C 10398G 10688A 10810C 10873C 11015G 11025C 11719A 11881T 12236A 12432T 12705T 12950G 13105G 13506T 13650T 13722G 14212C 14239T 14581C 14766T 14905A 14971C 15217A 15326G 15884A 16129A 16148T 16166G 16187T 16189C 16223T 16278T 16311C 16355T 16362C"),
    ("H13a2a", "263G 309.1C 315.1C 709A 750G 1008G 1438G 1768A 2259T 4769G 8860G 14872T 15326G 16519C"),
    ("L3e1c", "73G 150T 189G 200G 263G 309.1C 315.1C 750G 1438G 2352C 2706G 3106N 3675G 4769G 5460A 6221C 6587T 7028T 8289.1C 8289.2C 8289.3C 8289.4C 8289.5C 8289.6T 8289.7C 8289.8T 8289.9A 8289.10C 8289.11C 8289.12C 8289.13C 8289.14C 8289.15T 8289.16C 8289.17T 8289.18A 8860G 9540C 10398G 10819G 10873C 11719A 12705T 14152G 14212C 14323A 14766T 15301A 15326G 15670C 15942C 16327T"),
    ("H13a2b1", "263G 315.1C 709A 750G 1438G 2259T 4639C 4769G 5899.1C 7322G 8860G 13762G 14872T 15001C 15326G 16311C 16519C"),
    ("H2a2b3", "263G 309.1C 309.2T 4080C 8860G 15326G 16291T"),
    ("W1+119", "73G 94A 103A 118C 119C 189G 195C 198T 204C 207A 263G 709A 750G 1243C 1438G 2706G 3505G 4769G 5046A 5460A 7028T 7864T 8251A 8860G 8994A 11674T 11719A 11947G 12414C 12705T 14766T 15326G 15884C 16223T 16278T 16292T 16295T 16519C"),
    ("H100", "263G 315.1C 750G 1041G 1438G 4769G 8860G 9410G 12358G 13656C 15326G 16189C 16192T 16519C"),
]


def _hsd_tokens(text):
    """HSD-only spellings: range deletions `523-524d` and `522del` -> one `{p}d` each."""
    out = []
    for x in text.split():
        m = re.fullmatch(r"(\d+)-(\d+)d", x)
        if m:
            out += [f"{p}d" for p in range(int(m.group(1)), int(m.group(2)) + 1)]
            continue
        m = re.fullmatch(r"(\d+)(?:del|DEL)", x)
        out.append(f"{m.group(1)}d" if m else x)
    return out


class HaploGrepAgreementTests(_Base):
    def test_at_least_90_percent_exact_agreement(self):
        """Why: the scorer reimplements HaploGrep's weighted Kulczynski on its own tree; its
        published examples are the only external check that `!` handling, the rules step
        and the tie-break match. The threshold is not loosened (rule 11)."""
        t = _mt()
        self.assertGreaterEqual(len(HAPLOGREP_PROFILES), 20)
        hits, near, misses = 0, 0, []
        for expected, text in HAPLOGREP_PROFILES:
            profile, _ = L.normalise_profile(_hsd_tokens(text), t)
            top = L.score_profile(profile, t)[0][0]
            got = t.names[top]
            if got == expected:
                hits += 1
            else:
                misses.append((expected, got))
                if expected in t.names:
                    e = t.names.index(expected)
                    near += e in L._ancestors(t, top) or top in L._ancestors(t, e)
        rate = hits / len(HAPLOGREP_PROFILES)
        print(f"\nHaploGrep agreement: {hits}/{len(HAPLOGREP_PROFILES)} = {rate:.0%}; "
              f"ancestor/descendant among misses: {near}; misses: {misses}")
        self.assertGreaterEqual(rate, 0.90, misses)

    def test_h100_quality_matches_haplogrep_closely(self):
        """Why: HaploGrep 3 reports quality 0.8356 for this sample; the per-base insertion
        weight rule and dropped hotspots may move it only slightly."""
        t = _mt()
        profile, _ = L.normalise_profile(_hsd_tokens(HAPLOGREP_PROFILES[-1][1]), t)
        top, score = L.score_profile(profile, t)[0]
        self.assertEqual(t.names[top], "H100")
        self.assertAlmostEqual(score, 0.8356, delta=0.005)


# ── paternal line (miniature bundle) ──────────────────────────────────────────────────
MASK = [[3_000_000, 3_500_000]]
FILLER_BASE = 3_100_000
#   name, parent, reportable, markers (name, pos, ref, anc, der)
Y_NODES = [
    ("Y-Adam", -1, False, []),
    ("A", 0, True, [("a1", 3_000_101, "C", "C", "T"), ("a2", 3_000_102, "C", "C", "T"),
                    ("a3", 3_000_103, "C", "C", "T")]),
    ("B", 0, False, [("b1", 3_000_201, "G", "G", "A")]),                  # thin
    ("B1", 2, True, [("c1", 3_000_301, "C", "C", "T"), ("c2", 3_000_302, "C", "C", "T"),
                     ("c3", 3_000_303, "T", "C", "T")]),                  # c3: ref is derived
    ("B1z", 3, False, []),                                               # zero markers
    ("B1a", 4, True, [("d1", 3_000_401, "A", "A", "G"), ("d2", 3_000_402, "A", "A", "G"),
                      ("d3", 3_000_403, "A", "A", "G")]),
    ("B1a1", 5, True, [("e1", 3_000_501, "G", "G", "C"), ("e2", 3_000_502, "G", "G", "C"),
                       ("e3", 3_000_503, "C", "G", "C")]),                # e3: ref is derived
]
M = {m[0]: m for _, _, _, ms in Y_NODES for m in ms}


def _y_bundle(nodes=Y_NODES, mask=MASK, extra_markers=()):
    out_nodes, markers = [], []
    for i, (name, parent, rep, ms) in enumerate(nodes):
        out_nodes.append({"id": i, "name": name, "parent": parent, "reportable": rep,
                          "markers": [m[0] for m in ms]})
        for (n, pos, ref, anc, der) in ms:
            markers.append({"name": n, "aliases": [], "pos": pos, "ref": ref, "anc": anc,
                            "der": der, "node": i, "confirmed_by": "poznik_branch"})
    markers += list(extra_markers)
    return {"schema_version": 1, "kind": "ydna", "build": "GRCh37", "tree_name": "YFull YTree mini",
            "callable_mask": mask, "nodes": out_nodes, "markers": markers,
            "provenance": {}}


def _der_row(m, gt="1/1", filt="PASS", dp=40, gq=99):
    """The stored row at marker tuple `m`: its alt is the derived allele, except where the
    reference already carries the derived base (then the only possible row is ancestral)."""
    _, pos, ref, anc, der = m
    return ("chrY", pos, ref, der if ref == anc else anc, gt, filt, dp, gq)


def _der(name, gt="1/1", filt="PASS", dp=40, gq=99):
    return _der_row(M[name], gt, filt, dp, gq)


def _anc_call(name):
    """An observed ancestral call: only possible on a marker whose ref is the derived base."""
    _, pos, ref, anc, der = M[name]
    assert ref == der, name
    return ("chrY", pos, ref, anc, "1/1")


def _filler(n=1000, in_mask=True, gt="1/1"):
    base = FILLER_BASE if in_mask else 4_000_000
    return [("chrY", base + i, "A", "G", gt) for i in range(n)]


class PaternalTests(_Base):
    def setUp(self):
        super().setUp()
        L._Y_PATH = self.write("y.json", _y_bundle())

    def paternal(self, rows, **kw):
        self.genome(rows, **kw)
        return self.tool().paternal

    def assert_no_forbidden_words(self, section):
        text = section.model_dump_json()
        self.assertIsNone(FORBIDDEN.search(text), FORBIDDEN.search(text))
        self.assertNotIn("inferred", section.y_check.model_dump() if section.y_check else {})

    MALE = [_der("b1"), _der("c1"), _der("c2"), _der("d1"), _der("d2"), _der("d3")]

    def test_conflicts_cannot_count_as_observed_or_assumed_y_markers(self):
        pos = M["d1"][1]
        base = self.MALE[:3] + [_der("d2"), _der("d3")] + _filler()
        for alt, gt, usable in [("G", "0/0", False), ("C", "1", False),
                                ("G", "1/1", True), ("C", "0/0", True),
                                ("<NON_REF>", "0", True), ("<NON_REF>", "1", False)]:
            for rows in permutations([_der("d1", gt="1"), ("Y", pos, "A", alt, gt)]):
                with self.subTest(rows=rows):
                    result = self.paternal(base + list(rows), callable=[("Y", pos, pos, "callable")])
                    step = next(s for s in result.path if s.haplogroup == "B1a")
                    self.assertEqual((step.derived_called, step.derived_assumed, step.no_call_count),
                                     (2 + usable, 0, int(not usable)))
                    self.assertEqual(result.stats.nonhet_calls_in_mask, len(base) + usable)

    def test_path_places_at_the_deepest_reportable_node(self):
        """Why: the walk must reach the deepest well-supported branch and word it as a branch,
        never a leaf; c3 (ref is derived) has no row, which off-WGS is no_call."""
        p = self.paternal(self.MALE + _filler())
        self.assertTrue(p.available, p.reason)
        self.assertEqual(p.haplogroup, "B1a")
        self.assertEqual(p.label, "B1a or one of its sub-branches")
        self.assertEqual([s.haplogroup for s in p.path], ["B", "B1", "B1a"])
        self.assertEqual(p.tree, "YFull YTree mini")
        self.assert_no_forbidden_words(p)

    def test_reference_is_derived_marker_is_assumed_only_on_wgs(self):
        """Why: GRCh37 carries derived alleles on its own lineage, so a missing row can mean
        derived (D5); that is an assumption, labelled, and only on whole-genome-like data."""
        wgs = self.paternal(self.MALE + _filler(), total_variants=2_000_000, autosomes=True)
        b1 = next(s for s in wgs.path if s.haplogroup == "B1")
        self.assertEqual(b1.derived_count, 3)
        self.assertEqual(b1.derived_assumed, 1)
        self.assertGreaterEqual(wgs.stats.assumed_reference, 1)
        notwgs = self.paternal(self.MALE + _filler(), name="g2.db")
        b1 = next(s for s in notwgs.path if s.haplogroup == "B1")
        self.assertEqual((b1.derived_count, b1.derived_assumed, b1.no_call_count), (2, 0, 1))
        self.assertEqual(notwgs.stats.assumed_reference, 0)

    def test_assumed_reference_caveat_once_per_rule_and_absent_otherwise(self):
        """Why: D5 requires the assumption to be named, with the rule that applied."""
        wgs = self.paternal(self.MALE + _filler(), total_variants=2_000_000, autosomes=True)
        hits = [c for c in wgs.caveats if "assumed to match the reference" in c]
        self.assertEqual(len(hits), 1)
        self.assertIn("whole-genome", hits[0])
        track = self.paternal(self.MALE + _filler(), name="g2.db",
                              callable=[("Y", 3_000_000, 3_500_000, "callable")])
        hits = [c for c in track.caveats if "assumed to match the reference" in c]
        self.assertEqual(len(hits), 1)
        self.assertIn("coverage track", hits[0])
        none = self.paternal(self.MALE + _filler(), name="g3.db")
        self.assertFalse([c for c in none.caveats if "assumed to match the reference" in c])

    def test_coverage_track_decides_both_ways(self):
        """Why: with a coverage track the track, not the row count, says whether a missing
        row is the reference."""
        yes = self.paternal(self.MALE + _filler(), callable=[("chrY", 3_000_000, 3_500_000,
                                                              "callable")])
        self.assertEqual(next(s for s in yes.path if s.haplogroup == "B1").derived_assumed, 1)
        no = self.paternal(self.MALE + _filler(), name="g2.db", total_variants=2_000_000,
                           autosomes=True,
                           callable=[("chrY", 3_000_000, 3_500_000, "no_coverage")])
        self.assertEqual(no.stats.assumed_reference, 0)
        self.assertEqual(next(s for s in no.path if s.haplogroup == "B1").no_call_count, 1)

    def test_coverage_track_is_read_in_bulk_not_per_marker(self):
        """Why: D17 - one indexed `callable_regions` probe per bundled marker cost 23 s per
        call with a 20,000-interval track (0.24 s without) and had not finished after four
        minutes at 200,000. The number of track queries must not depend on the marker count."""
        rows = self.MALE + _filler()
        self.genome(rows, callable=[("chrY", 3_000_000 + 1000 * i, 3_000_999 + 1000 * i,
                                     "callable") for i in range(400)])
        with closing(config.connect_ro("genome")) as gn:
            seen = []
            gn.set_trace_callback(seen.append)
            sec = L._section_paternal(
                gn, L._Ctx(population=None, fun_ctx=genome_context.GenotypeContext(),
                           has_track=True))
            gn.set_trace_callback(None)
        hits = [s for s in seen if "callable_regions" in s and "sqlite_master" not in s
                and "callable_regions_meta" not in s]
        self.assertLessEqual(len(hits), len(L._Y_CHROMS), hits)   # one read per spelling
        self.assertTrue(sec.available, sec.reason)
        self.assertEqual(sec.haplogroup, "B1a")
        self.assertGreater(len(L._load_y().markers), len(hits) * 4)   # markers >> queries

    def test_bulk_track_lookup_answers_what_the_per_site_probe_would(self):
        """Why: D17 is a speed fix, not a behaviour change: the bulk read must give exactly
        `callable_status`'s answer on validated non-overlapping intervals, including
        at boundaries and across chromosome spellings."""
        from mcp_server.coverage import callable_status
        cov = [("chrY", 3_000_100, 3_000_200, "callable"),
               ("chrY", 3_000_300, 3_000_400, "no_coverage"),
               ("chrY", 3_000_201, 3_000_250, "no_coverage"),
               ("Y", 3_000_500, 3_000_600, "callable")]
        self.genome(_filler(), callable=cov)
        with closing(config.connect_ro("genome")) as gn:
            track = L._y_track(gn, MASK)
            for pos in (3_000_099, 3_000_100, 3_000_200, 3_000_250, 3_000_350, 3_000_450,
                        3_000_550, 3_000_700):
                probe = callable_status(gn, [("Y", pos), ("chrY", pos)])
                self.assertEqual(L._y_track_status(track, pos),
                                 probe[0] if probe else None, pos)

    def test_a_deletion_over_a_marker_base_is_a_no_call(self):
        """Why: D24 - a called deletion says the base is not there, so it cannot be an assumed
        reference. Reporting a branch at `high` confidence when every defining call was
        deleted is not acceptable at any incidence."""
        nodes = [("Y-Adam", -1, False, []), ("R", 0, True, self.R_OBSERVABLE),
                 ("R1", 1, True, self.R1_ASSUMED)]
        L._Y_PATH = self.write("ydel.json", _y_bundle(nodes))
        L._reset_caches()
        observed = [_der_row(m) for m in self.R_OBSERVABLE]
        p = self.paternal(observed + _filler(), total_variants=2_000_000, autosomes=True)
        self.assertEqual(p.haplogroup, "R1")             # assumed from the reference
        # one deletion anchored at 3,000,600 removes bases 601-604, R1's three marker sites
        deletion = ("chrY", 3_000_600, "AAAAA", "A", "1/1")
        q = self.paternal(observed + [deletion] + _filler(), name="del.db",
                          total_variants=2_000_000, autosomes=True)
        self.assertEqual(q.haplogroup, "R")
        self.assertEqual(q.stats.assumed_reference, 0)
        self.assertNotIn("R1", [s.haplogroup for s in q.path])
        self.assertGreaterEqual(q.stats.no_call, 3)

    def test_a_result_with_no_bundled_markers_below_it_says_so(self):
        """Why: D26 - telling an M-haplogroup genome "K or one of its sub-branches" is true
        but unhelpful when the bundle holds no marker below K at all. That is a statement
        about the marker set, not about the person, and the caveats must make it."""
        p = self.paternal(self.MALE + [_der("e1"), _der("e2")] + _filler(),
                          total_variants=2_000_000, autosomes=True)
        self.assertEqual(p.haplogroup, "B1a1")          # the deepest node in the bundle
        self.assertTrue(any("holds no marker below B1a1" in c for c in p.caveats), p.caveats)
        q = self.paternal(self.MALE + _filler(), name="above.db")
        self.assertEqual(q.haplogroup, "B1a")           # B1a1 is below it, with markers
        self.assertFalse([c for c in q.caveats if "holds no marker below" in c])

    def test_one_conflicting_call_is_listed_and_lowers_confidence(self):
        """Why: an ancestral call on the path is evidence against it and must be shown. The
        bands are asserted by name (D23: comparing one computed band with another cannot
        fail): on this 9-derived path one conflict is already more than 1 in 10, which is
        `low`, while the clean path reaches `high`."""
        clean = self.paternal(self.MALE + [_der("e1"), _der("e2")] + _filler(),
                              name="g0.db", total_variants=2_000_000, autosomes=True)
        self.assertEqual(clean.confidence, "high")
        self.assertEqual(clean.conflicting_markers_total, 0)
        self.assertGreaterEqual(clean.support.path_called + clean.support.path_assumed,
                                L.Y_CONF_HIGH_TOTAL_DERIVED)
        p = self.paternal(self.MALE + [_anc_call("c3")] + _filler(), total_variants=2_000_000,
                          autosomes=True)
        self.assertEqual([c.marker for c in p.conflicting_markers], ["c3"])
        self.assertEqual(p.conflicting_markers_total, 1)
        self.assertEqual(p.confidence, "low")
        self.assertTrue(any("show the ancestral allele" in c for c in p.caveats))

    def test_confidence_bands_are_proportional_not_absolute(self):
        """Why: D15 - with an absolute ceiling of one conflicting marker, 205 of 211 simulated
        genomes came back `low` at a 2% marker error rate, because a long path collects a few
        contradicting calls however good it is. The bands count conflicts as a share of the
        path's markers: 1 in 50 is still `high`, over 1 in 10 is `low`."""
        a = L.y_allowed_ancestral
        self.assertEqual((a(160, 4), a(3, 0), a(19, 1), a(20, 0)), (8, 0, 1, 1))
        self.assertEqual(a(100, 2, L.Y_CONF_HIGH_ANCESTRAL_DENOM), 2)    # 1 in 50: high
        self.assertEqual(a(100, 2, L.Y_CONF_LOW_ANCESTRAL_DENOM), 10)
        def bundle(name, n_der, n_anc):
            node = [(f"k{i}", 3_010_000 + i, "C", "C", "T") for i in range(n_der)] + \
                   [(f"j{i}", 3_011_000 + i, "T", "C", "T") for i in range(n_anc)]
            L._Y_PATH = self.write(name, _y_bundle([("Y-Adam", -1, False, []),
                                                    ("K", 0, True, node)]))
            L._reset_caches()
            return [("chrY", 3_010_000 + i, "C", "T", "1/1") for i in range(n_der)] + \
                   [("chrY", 3_011_000 + i, "T", "C", "1/1") for i in range(n_anc)]
        # 100 derived markers and 2 conflicts: `low` before this change (more than one
        # conflicting marker was `low` outright); `high` now, because 2 <= 102 // 50.
        p = self.paternal(bundle("yband.json", 100, 2) + _filler())
        self.assertEqual((p.haplogroup, p.conflicting_markers_total), ("K", 2))
        self.assertEqual(p.confidence, "high")
        # 12 conflicts out of 115 on the path is over 1 in 10: `low`. They sit on the node
        # walked through, not on the reported one - the result rule's own 1 in 20 keeps the
        # reported node's share below the band's 1 in 10, so the two rules cannot disagree.
        node = [(f"k{i}", 3_010_000 + i, "C", "C", "T") for i in range(100)] + \
               [(f"j{i}", 3_011_000 + i, "T", "C", "T") for i in range(12)]
        L._Y_PATH = self.write("yband2.json", _y_bundle([
            ("Y-Adam", -1, False, []), ("K", 0, True, node),
            ("K1", 1, True, [("m1", 3_012_001, "C", "C", "T"), ("m2", 3_012_002, "C", "C", "T"),
                             ("m3", 3_012_003, "C", "C", "T")])]))
        L._reset_caches()
        rows2 = [("chrY", 3_010_000 + i, "C", "T", "1/1") for i in range(100)] + \
                [("chrY", 3_011_000 + i, "T", "C", "1/1") for i in range(12)] + \
                [("chrY", 3_012_001 + i, "C", "T", "1/1") for i in range(3)]
        p2 = self.paternal(rows2 + _filler(), name="band2.db")
        self.assertEqual((p2.haplogroup, p2.conflicting_markers_total), ("K1", 12))
        self.assertEqual(p2.confidence, "low")

    def test_result_rule_tolerates_ancestral_markers_in_proportion(self):
        """Why: D15 - an absolute ceiling of zero ancestral markers rejects exactly the
        best-supported nodes. A true E-M2 genome reported `available: false` at a 2% error
        rate while E-M2 itself had about 160 derived markers against 4; a node whose evidence
        is 160-to-4 is better supported than a three-marker node with 3-to-0."""
        many = [(f"k{i}", 3_010_000 + i, "C", "C", "T") for i in range(40)] + \
               [(f"j{i}", 3_011_000 + i, "T", "C", "T") for i in range(2)]
        nodes = [("Y-Adam", -1, False, []), ("K", 0, True, many)]
        L._Y_PATH = self.write("yprop.json", _y_bundle(nodes))
        L._reset_caches()
        rows = [("chrY", 3_010_000 + i, "C", "T", "1/1") for i in range(40)] + \
               [("chrY", 3_011_000 + i, "T", "C", "1/1") for i in range(2)]
        p = self.paternal(rows + _filler())
        self.assertEqual(p.haplogroup, "K")          # 2 <= 42 // 20, so K is reportable
        self.assertEqual((p.support.path_called, p.conflicting_markers_total), (40, 2))
        # a three-marker node keeps the absolute floor: one conflict out of three is fatal
        thin = [("Y-Adam", -1, False, []),
                ("T", 0, True, [("t1", 3_010_001, "C", "C", "T"), ("t2", 3_010_002, "C", "C", "T"),
                                ("t3", 3_010_003, "T", "C", "T")])]
        L._Y_PATH = self.write("ythin.json", _y_bundle(thin))
        L._reset_caches()
        q = self.paternal([("chrY", 3_010_001, "C", "T", "1/1"),
                           ("chrY", 3_010_002, "C", "T", "1/1"),
                           ("chrY", 3_010_003, "T", "C", "1/1")] + _filler(), name="thin.db")
        self.assertFalse(q.available)
        self.assertIn("at most 1 in 20", q.reason)
        self.assertIn("2 derived and 1 ancestral markers were read", q.reason)

    def test_unsupported_reason_states_the_counts_it_rests_on(self):
        """Why: D15 - the old text said "no Y-chromosome marker ... was supported strongly
        enough" while the walked path held about 160 derived markers. A refusal may not claim
        an absence that its own counts contradict."""
        nodes = [("Y-Adam", -1, False, []),
                 ("T", 0, True, [("t1", 3_010_001, "C", "C", "T"), ("t2", 3_010_002, "C", "C", "T"),
                                 ("t3", 3_010_003, "T", "C", "T")])]
        L._Y_PATH = self.write("yr.json", _y_bundle(nodes))
        L._reset_caches()
        p = self.paternal([("chrY", 3_010_001, "C", "T", "1/1"),
                           ("chrY", 3_010_003, "T", "C", "1/1")] + _filler())
        self.assertFalse(p.available)
        self.assertNotIn("no Y-chromosome marker", p.reason)
        self.assertIn("met the rule for naming a haplogroup", p.reason)
        self.assertIn(f"{p.stats.derived} derived and {p.stats.ancestral} ancestral markers "
                      "were read", p.reason)
        self.assertGreater(p.stats.derived, 0)        # the reason cannot deny what it counts
        self.assert_no_forbidden_words(p)

    def test_heterozygous_rows_are_ignored_and_counted(self):
        """Why: one Y copy outside the PAR makes a het call a caller artefact (research
        3.3); it must not move the placement."""
        het = [("chrY", M["d1"][1], "A", "G", "0/1"), ("chrY", 3_000_999, "A", "G", "0/1")]
        p = self.paternal(self.MALE[:3] + [_der("d2"), _der("d3")] + het + _filler())
        self.assertEqual(p.haplogroup, "B1a")
        self.assertEqual(p.stats.heterozygous_sites_ignored, 2)
        self.assertEqual(next(s for s in p.path if s.haplogroup == "B1a").no_call_count, 1)
        self.assertTrue(any("heterozygous" in c for c in p.caveats))

    def test_outside_mask_rows_and_markers_are_ignored(self):
        """Why: calls outside the callable mask are unreliable; a bundle marker there is
        dropped at load (defence in depth)."""
        outside = {"name": "zz", "aliases": [], "pos": 5_000_000, "ref": "C", "anc": "C",
                   "der": "T", "node": 1, "confirmed_by": "poznik_branch"}
        L._Y_PATH = self.write("y2.json", _y_bundle(extra_markers=[outside]))
        L._reset_caches()
        rows = self.MALE + _filler() + [("chrY", 5_000_000, "C", "T", "1/1")]
        p = self.paternal(rows)
        self.assertEqual(p.haplogroup, "B1a")
        self.assertEqual(L._load_y().skipped, {"outside_mask": 1})

    def test_thin_and_no_call_intermediates_are_looked_through(self):
        """Why: a deeper node below a node whose only marker is no_call (het) must stay
        reachable, and the thin node itself is never the answer."""
        het_b1 = ("chrY", M["b1"][1], "G", "A", "0/1")
        p = self.paternal([het_b1] + self.MALE[1:] + _filler())
        self.assertEqual(p.haplogroup, "B1a")
        b = next(s for s in p.path if s.haplogroup == "B")
        self.assertEqual((b.derived_count, b.no_call_count), (0, 1))
        self.assertNotIn("B1z", [s.haplogroup for s in p.path])   # zero-marker node omitted

    def test_dead_end_child_stops_the_walk(self):
        """Why: a child with more ancestral than derived calls is not the lineage."""
        rows = self.MALE + [("chrY", M["e3"][1], "C", "G", "1/1")] + _filler()
        p = self.paternal(rows)
        self.assertEqual(p.haplogroup, "B1a")

    def test_in_mask_floor_blocks_reference_only_placements(self):
        """Why: a WGS-like genome whose chrY rows are all het or outside the mask would be
        walked down the reference's own lineage by assumed markers alone."""
        rows = _filler(600, in_mask=True, gt="0/1") + _filler(600, in_mask=False)
        p = self.paternal(rows, total_variants=2_000_000, autosomes=True)
        self.assertFalse(p.available)
        self.assertIn("Too few usable Y calls", p.reason)
        self.assertEqual(p.stats.nonhet_calls_in_mask, 0)
        self.assertIsNone(p.haplogroup)

    def test_placeholders_and_unusable_genotypes_cannot_lift_the_y_evidence_floor(self):
        for alt, gt in (("G", "1/1/1"), ("G", "-1/-1"), (".", "1"),
                        ("<NON_REF>", "1/1"), ("<*>", "1"), ("*", "1")):
            with self.subTest(alt=alt, gt=gt):
                extra = [("chrY", FILLER_BASE + i, "A", alt, gt) for i in range(1000)]
                result = self.paternal(self.MALE + extra)
                self.assertFalse(result.available)
                self.assertEqual(result.stats.nonhet_calls_in_mask, len(self.MALE))

    # R's markers can be observed (the reference carries the ancestral base); R1's cannot
    # (the reference already carries the derived base), so R1 is only ever assumed derived.
    R_OBSERVABLE = [("q1", 3_000_701, "C", "C", "T"), ("q2", 3_000_702, "C", "C", "T"),
                    ("q3", 3_000_703, "C", "C", "T")]
    R1_ASSUMED = [("r1", 3_000_601, "T", "C", "T"), ("r2", 3_000_602, "T", "C", "T"),
                  ("r3", 3_000_603, "T", "C", "T")]

    def test_all_assumed_result_node_is_low_confidence(self):
        """Why: a reported branch resting only on reference-assumed markers is not an
        observation of that branch, even when the path above it was observed (D5, D18)."""
        nodes = [("Y-Adam", -1, False, []), ("R", 0, True, self.R_OBSERVABLE),
                 ("R1", 1, True, self.R1_ASSUMED)]
        L._Y_PATH = self.write("y3.json", _y_bundle(nodes))
        L._reset_caches()
        p = self.paternal([_der_row(m) for m in self.R_OBSERVABLE] + _filler(),
                          total_variants=2_000_000, autosomes=True)
        self.assertEqual(p.haplogroup, "R1")
        self.assertEqual(p.confidence, "low")
        self.assertEqual((p.support.result_called, p.support.path_called), (0, 3))
        self.assertTrue(any("assumed from the reference genome" in c for c in p.caveats))

    def test_placement_with_no_observed_call_on_the_path_is_refused(self):
        """Why: D18 - the review got `available: true` and "R-L151 or one of its sub-branches"
        from a genome with no Y marker observed at all, which is the reference's own lineage
        read back. The in-mask hom-alt floor does not catch it (those calls can all sit at
        non-marker positions), so a result needs at least one observed derived call."""
        nodes = [("Y-Adam", -1, False, []), ("R", 0, True, self.R1_ASSUMED)]
        L._Y_PATH = self.write("y3.json", _y_bundle(nodes))
        L._reset_caches()
        p = self.paternal(_filler(), total_variants=2_000_000, autosomes=True)
        self.assertFalse(p.available)
        self.assertIsNone(p.haplogroup)
        self.assertIsNone(p.label)
        self.assertIn("was observed in a stored call", p.reason)
        self.assertIn("only the reference genome", p.reason)
        self.assertGreaterEqual(p.stats.nonhet_calls_in_mask, L.Y_INMASK_CALLS_MIN)
        self.assert_no_forbidden_words(p)

    def test_calls_that_say_something_are_never_assumed_reference(self):
        """Why: 0/0, ./. and failing-filter rows mean the caller saw the site; reading them
        as the reference would invent calls."""
        for i, row in enumerate([("chrY", M["c3"][1], "T", "C", "0/0"),
                                 ("chrY", M["c3"][1], "T", "C", "./."),
                                 ("chrY", M["c3"][1], "T", "C", "1/1", "LowQual")]):
            p = self.paternal(self.MALE + [row] + _filler(), name=f"g{i}.db",
                              total_variants=2_000_000, autosomes=True)
            b1 = next(s for s in p.path if s.haplogroup == "B1")
            self.assertEqual((b1.no_call_count, b1.derived_assumed), (1, 0), row)
            self.assertGreaterEqual(p.stats.no_call_rows, 1)

    def test_low_confidence_row_is_used_and_counted(self):
        """Why: low depth or GQ is reported, not hidden, and does not void the call."""
        rows = [_der("b1", dp=3, gq=5)] + self.MALE[1:] + _filler()
        p = self.paternal(rows)
        self.assertEqual(p.haplogroup, "B1a")
        self.assertEqual(p.stats.low_confidence_rows, 1)
        self.assertTrue(any("low read depth" in c for c in p.caveats))

    def test_per_marker_precedence(self):
        """Why: rows at a marker are judged together; an indel, a het, or two different alts
        void the call, and duplicate identical rows count once."""
        d1 = M["d1"][1]
        cases = {
            "indel+snv": [("chrY", d1, "A", "AT", "1/1"), _der("d1")],
            "indel alone": [("chrY", d1, "A", "AT", "1/1")],
            "het+homalt": [("chrY", d1, "A", "G", "0/1"), _der("d1")],
            "two alts": [("chrY", d1, "A", "G", "1/1"), ("chrY", d1, "A", "T", "1/1")],
        }
        base = self.MALE[:3] + [_der("d2"), _der("d3")] + _filler()
        for i, (label, rows) in enumerate(cases.items()):
            p = self.paternal(base + rows, name=f"p{i}.db", total_variants=2_000_000,
                              autosomes=True)
            step = next(s for s in p.path if s.haplogroup == "B1a")
            self.assertEqual((step.derived_count, step.no_call_count), (2, 1), label)
        p = self.paternal(base + [_der("d1"), _der("d1")], name="dup.db")
        self.assertEqual(next(s for s in p.path if s.haplogroup == "B1a").derived_count, 3)

    def test_conflicting_markers_total_beyond_the_cap(self):
        """Why: more than 50 conflicts are cut, and the total must still be stated."""
        big = [(f"k{i}", 3_010_000 + i, "C", "C", "T") for i in range(60)] + \
              [(f"j{i}", 3_020_000 + i, "T", "C", "T") for i in range(55)]
        nodes = [("Y-Adam", -1, False, []), ("K", 0, True, big)]
        L._Y_PATH = self.write("y4.json", _y_bundle(nodes))
        L._reset_caches()
        rows = [("chrY", 3_010_000 + i, "C", "T", "1/1") for i in range(60)] + \
               [("chrY", 3_020_000 + i, "T", "C", "1/1") for i in range(55)]
        nodes2 = nodes + [("K1", 1, True, [("m1", 3_030_001, "C", "C", "T"),
                                           ("m2", 3_030_002, "C", "C", "T"),
                                           ("m3", 3_030_003, "C", "C", "T")])]
        L._Y_PATH = self.write("y5.json", _y_bundle(nodes2))
        L._reset_caches()
        rows += [("chrY", 3_030_001 + i, "C", "T", "1/1") for i in range(3)]
        p = self.paternal(rows + _filler())
        self.assertEqual(p.haplogroup, "K1")
        self.assertEqual(len(p.conflicting_markers), 50)
        self.assertEqual(p.conflicting_markers_total, 55)
        self.assertTrue(any("showing 50 of 55" in c for c in p.caveats))

    def test_bundle_missing_reason_outranks_no_y(self):
        """Why: a server-side fault must not be masked as a property of the data."""
        L._Y_PATH = os.path.join(self.tmp, "absent.json")
        L._reset_caches()
        p = self.paternal([("1", 100, "A", "G", "0/1")])
        self.assertFalse(p.available)
        self.assertIn("lineage_y.json", p.reason)
        self.assertFalse(p.y_check.y_detected)
        self.assertIsNone(p.stats)

    def test_no_y_and_too_few_have_different_reasons(self):
        """Why: a chip or exome with a real Y can have few chrY rows; it must never be told
        'no Y was detected' (D8), and a not-WGS upload gets the extra sentence."""
        zero = self.paternal([("X", 3_000_000, "A", "G", "0/1")])
        self.assertIn("No Y chromosome was detected", zero.reason)
        self.assertIn("does not look like whole-genome data", zero.reason)
        few = self.paternal(_filler(500), name="g2.db")
        self.assertIn("Too few chrY calls (500", few.reason)
        self.assertNotIn("No Y chromosome was detected", few.reason)
        wgs = self.paternal(_filler(500), name="g3.db", total_variants=2_000_000, autosomes=True)
        self.assertNotIn("does not look like whole-genome", wgs.reason)
        for sec in (zero, few, wgs):
            self.assert_no_forbidden_words(sec)
            self.assertFalse(sec.y_check.y_detected)

    def test_female_pattern_genome_reads_as_data_property(self):
        """Why: D8 - the section never states anything about the person's sex or gender."""
        rows = [("X", 3_000_000 + i, "A", "G", "0/1") for i in range(50)] + \
               [(str(c), 5000 + i, "A", "G", "0/1") for c in range(1, 4) for i in range(30)] + \
               [(str(c), 9000 + i, "A", "G", "1/1") for c in range(1, 4) for i in range(10)] + \
               [("X", 4_000_000 + i, "A", "G", "1/1") for i in range(10)] + _filler(5)
        p = self.paternal(rows)
        self.assertFalse(p.available)
        self.assertEqual(p.y_check.y_calls, 5)
        self.assertIsNotNone(p.y_check.x_het_ratio)
        self.assertNotIn("inferred", p.y_check.model_dump())
        self.assert_no_forbidden_words(p)

    # a genotyping-array-sized spread of X and autosome rows, enough for a real het ratio
    SEX_ROWS = ([("X", 3_000_000 + i, "A", "G", "1/1") for i in range(400)]
                + [("X", 4_000_000 + i, "A", "G", "0/1") for i in range(8)]
                + [(str(c), 5_000 + i, "A", "G", "0/1") for c in range(1, 23)
                   for i in range(60)]
                + [(str(c), 9_000 + i, "A", "G", "1/1") for c in range(1, 23)
                   for i in range(40)])

    def test_sex_check_answers_without_the_full_table_aggregate(self):
        """Why: D28 - `variant_stats.variant_stats` is one grouped scan over every row of the
        genome, and on the real 85-million-row genome it cost 14.6 s of a 17.4 s
        `lineage()` call, to answer two questions about chrX and chrY whose own marker work
        costs 0.1 s. With no precomputed statistics the section answers them from bounded
        queries instead, and must get the same numbers the aggregate would have given."""
        path = self.genome(self.MALE + _filler() + self.SEX_ROWS)
        with sqlite3.connect(f"file:{path}?mode=ro", uri=True) as gn:
            gn.row_factory = sqlite3.Row
            _, sx_full, _ = variant_stats.fold_stats(
                variant_stats.variant_stats(gn), no_rsid_note=summary_checks.NO_RSID_NOTE)
            sx_cheap, sampled = L._sex_inputs_bounded(gn)
            self.assertFalse(sampled)          # this fixture fits in the sample: exact
            for k, v in sx_full.items():          # every input the sex check reads
                self.assertEqual(sx_cheap[k], v, k)
            self.assertEqual(summary_checks.sex_check(sx_cheap, None),
                             summary_checks.sex_check(sx_full, None))
        # and the aggregate is not reachable from this module at all
        self.assertFalse(hasattr(L, "variant_stats"),
                         "lineage must not hold a reference to the full-table aggregate")
        with mock.patch.object(variant_stats, "variant_stats",
                               side_effect=AssertionError("full-table aggregate called")):
            p = self.paternal(self.MALE + _filler() + self.SEX_ROWS)
        self.assertEqual(p.y_check.y_calls, 1006)      # 6 markers + 1,000 filler rows
        self.assertIsNotNone(p.y_check.x_het_ratio)

    def test_stored_statistics_are_used_when_they_exist(self):
        """Why: D28 - the cheap path is for genomes with nothing precomputed; where
        `genome_summary` has already stored the statistics they are exact and paid for, so
        they are used and the sampled path is not."""
        self.genome(self.MALE + _filler() + self.SEX_ROWS)
        path = os.environ["GENOME_DB"]
        with sqlite3.connect(path) as w:
            w.row_factory = sqlite3.Row
            stats = variant_stats.variant_stats(w)
            stats["stats_version"] = variant_stats.STATS_VERSION
            stats["row_count"] = w.execute("SELECT count(*) FROM variants").fetchone()[0]
            w.execute("INSERT OR REPLACE INTO meta VALUES ('genome_summary_stats', ?)",
                      (json.dumps(stats),))
        with mock.patch.object(L, "_sex_inputs_bounded",
                               side_effect=AssertionError("sampled path used")):
            p = self.tool().paternal          # the same db, meta and all
        self.assertEqual(p.y_check.y_calls, 1006)

    def test_the_het_ratio_says_whether_it_is_exact_or_sampled(self):
        """Why: D29 - the ratio became sampled on a large genome with nothing precomputed,
        and exact again once a backfill stores the statistics. A number in the response that
        changes meaning depending on whether a job has run, with nothing in the response
        saying which it is, is the drift this round exists to remove. `y_calls`, the gate,
        is exact in every case."""
        small = self.paternal(self.MALE + _filler() + self.SEX_ROWS)
        self.assertEqual(small.y_check.x_het_ratio_basis, "exact")   # read whole
        self.assertIsNotNone(small.y_check.x_het_ratio)
        wide = [("X", 3_000_000 + i, "A", "G", "0/1" if i % 3 else "1/1")
                for i in range(L.SEX_SAMPLE_ROWS + 500)]
        big = self.paternal(self.MALE + _filler() + self.SEX_ROWS + wide, name="wide2.db")
        self.assertEqual(big.y_check.x_het_ratio_basis, "sampled")   # the cap was reached
        self.assertIsNotNone(big.y_check.x_het_ratio)
        self.assertEqual(big.y_check.y_calls, small.y_check.y_calls)  # the gate is exact
        # no ratio at all (no X rows) -> no claim about one
        none = self.paternal(self.MALE + _filler(), name="nox.db")
        self.assertIsNone(none.y_check.x_het_ratio)
        self.assertIsNone(none.y_check.x_het_ratio_basis)

    def test_stored_statistics_report_an_exact_ratio(self):
        """Why: D29 - the precomputed path counts every row, so its ratio is exact and must
        say so; this is the difference the field exists to make visible."""
        self.genome(self.MALE + _filler() + self.SEX_ROWS)
        self._store_stats(os.environ["GENOME_DB"])
        p = self.tool().paternal
        self.assertEqual(p.y_check.x_het_ratio_basis, "exact")

    def _store_stats(self, path, bump_rows=0):
        """Write a genuine `genome_summary_stats` value for this genome, as
        `build_genome_summary.py` does."""
        with sqlite3.connect(path) as w:
            w.row_factory = sqlite3.Row
            stats = variant_stats.variant_stats(w)
            stats["row_count"] = w.execute(
                "SELECT count(*) FROM variants").fetchone()[0] + bump_rows
            w.execute("INSERT OR REPLACE INTO meta VALUES ('genome_summary_stats', ?)",
                      (json.dumps(stats),))
        return stats

    def test_stored_statistics_are_validated_without_counting_the_table(self):
        """Why: D30 - the staleness check was `count(*) FROM variants`, an index scan over
        every row (2.02 s cold at 10 million rows, against 0.011 s for one `max(rowid)`
        seek) sitting on the path taken *because* the
        statistics were precomputed: backfilling them would have introduced the cost D28
        removed. The bounded check must keep the contract - stale statistics are still
        detected and ignored - which is what this pins."""
        path = self.genome(self.MALE + _filler() + self.SEX_ROWS)
        stats = self._store_stats(path)
        raw = json.dumps(stats)
        with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as gn:
            gn.row_factory = sqlite3.Row
            seen = []
            gn.set_trace_callback(seen.append)
            self.assertIsNotNone(variant_stats.stored_stats(gn, raw))        # fresh: accepted
            self.assertFalse([s for s in seen if "count(*) from variants" in
                              " ".join(s.split()).lower()], seen)
            # a wrong row count is still stale, in both directions
            self.assertIsNone(variant_stats.stored_stats(gn, json.dumps(
                dict(stats, row_count=stats["row_count"] + 1))))
            self.assertIsNone(variant_stats.stored_stats(gn, json.dumps(
                dict(stats, row_count=stats["row_count"] - 1))))
            self.assertIsNone(variant_stats.stored_stats(gn, json.dumps(
                dict(stats, row_count=None))))
            self.assertIsNone(variant_stats.stored_stats(gn, json.dumps(
                dict(stats, stats_version=variant_stats.STATS_VERSION + 1))))
        # a row appended after the statistics were stored: detected
        with sqlite3.connect(path) as w:
            w.execute("INSERT INTO variants(chrom,pos,ref,alt,gt) VALUES ('1',99,'A','G','0/1')")
            w.execute("UPDATE meta SET value=? WHERE key='total_variants'", (stats["row_count"]+1,))
        fresh = self._store_stats(path)
        with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as gn:
            gn.row_factory = sqlite3.Row
            self.assertIsNone(variant_stats.stored_stats(gn, raw))
            # Updating only the total leaves stale per-contig counts.
            self.assertIsNone(variant_stats.stored_stats(gn, json.dumps(
                dict(stats, row_count=fresh["row_count"]))))
            self.assertEqual(variant_stats.stored_stats(gn, json.dumps(fresh)), fresh)

    def test_the_recorded_upload_count_is_the_free_witness(self):
        """Why: D30 - `meta.total_variants` is written by the uploader in the same
        transaction as the rows, so it is the one row count available at no cost at all.
        Statistics whose own count disagrees with it describe a different table and are
        stale, and that is decided before any query touches `variants`."""
        path = self.genome(self.MALE + _filler() + self.SEX_ROWS)
        stats = self._store_stats(path)
        with closing(sqlite3.connect(path)) as w:
            w.execute("INSERT OR REPLACE INTO meta VALUES ('total_variants', ?)",
                      (str(stats["row_count"] + 5),))
            w.commit()
        with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as gn:
            gn.row_factory = sqlite3.Row
            seen = []
            gn.set_trace_callback(seen.append)
            self.assertFalse(variant_stats.row_count_matches(gn, stats["row_count"]))
            self.assertFalse([s for s in seen if "from variants" in s.lower()], seen)
        with closing(sqlite3.connect(path)) as w:            # agreeing again: accepted
            w.execute("INSERT OR REPLACE INTO meta VALUES ('total_variants', ?)",
                      (str(stats["row_count"]),))
            w.commit()
        with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as gn:
            gn.row_factory = sqlite3.Row
            self.assertTrue(variant_stats.row_count_matches(gn, stats["row_count"]))

    def test_statistics_for_a_table_with_gaps_in_its_ids_are_still_checked(self):
        """Why: D30 - `max(rowid)` decides the dense table every upload produces, but it is
        not the answer on a table whose ids have gaps: there the bounded count decides, and
        it must decide exactly as the full count did, accepting the true size and rejecting
        every other."""
        path = self.genome(self.MALE + _filler() + self.SEX_ROWS)
        with sqlite3.connect(path) as w:
            w.execute("DELETE FROM variants WHERE rowid IN (2, 4, 6)")
            n = w.execute("SELECT count(*) FROM variants").fetchone()[0]
            m = w.execute("SELECT max(rowid) FROM variants").fetchone()[0]
            w.execute("UPDATE meta SET value=? WHERE key='total_variants'", (n,))
        self.assertNotEqual(n, m)                       # gaps: the cheap fact cannot decide
        with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as gn:
            gn.row_factory = sqlite3.Row
            self.assertTrue(variant_stats.row_count_matches(gn, n))
            self.assertFalse(variant_stats.row_count_matches(gn, n + 1))
            self.assertFalse(variant_stats.row_count_matches(gn, n - 1))
            self.assertFalse(variant_stats.row_count_matches(gn, 0))

    def test_the_one_stale_state_the_bounded_check_cannot_see(self):
        """Why: D30 asks for the contract kept, and this is the single place it is narrowed,
        written down rather than left for someone to discover. A row count equal to the
        greatest rowid is accepted without counting, so statistics stored *before* a deletion
        that left the greatest rowid in place are still accepted. Telling that state from a
        dense, fresh table needs the real count, and the real count cannot be had without
        scanning every row - which is the cost D30 exists to remove. Nothing in this codebase
        deletes a variant row, and an in-place UPDATE of one was invisible to the full count
        too. If that ever changes, this test is the one to read: deleting a row **including**
        the greatest rowid is still detected, as the second half shows."""
        path = self.genome(self.MALE + _filler() + self.SEX_ROWS)
        with closing(sqlite3.connect(path)) as w:
            before = w.execute("SELECT count(*) FROM variants").fetchone()[0]
            w.execute("DELETE FROM variants WHERE rowid = 3")      # not the greatest
            w.commit()
        with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as gn:
            gn.row_factory = sqlite3.Row
            self.assertTrue(variant_stats.row_count_matches(gn, before))   # the accepted narrowing
        with closing(sqlite3.connect(path)) as w:
            w.execute("DELETE FROM variants WHERE rowid = (SELECT max(rowid) FROM variants)")
            w.commit()
        with closing(sqlite3.connect(f"file:{path}?mode=ro", uri=True)) as gn:
            gn.row_factory = sqlite3.Row
            self.assertFalse(variant_stats.row_count_matches(gn, before))  # still detected

    def test_sex_check_genotype_reads_are_bounded_per_contig(self):
        """Why: D28 - "bounded" has to mean bounded: the genotype column is not in any index,
        so every row the sample takes is a row read. The sample is capped per contig, which
        is what keeps the cost flat as the genome grows; below the cap it is exact, which is
        why every array-sized upload and every fixture here still gets exact counts."""
        rows = [("X", 3_000_000 + i, "A", "G", "0/1" if i % 3 else "1/1")
                for i in range(L.SEX_SAMPLE_ROWS + 500)]
        path = self.genome(rows + self.MALE + _filler(), name="wide.db")
        with sqlite3.connect(f"file:{path}?mode=ro", uri=True) as gn:
            gn.row_factory = sqlite3.Row
            n, het, homalt, hap = L._gt_counts(gn, L._X_CHROMS, "X")
            self.assertEqual(n, L.SEX_SAMPLE_ROWS)          # capped, not 5,500
            self.assertEqual(het + homalt + hap, n)
            whole = L._gt_counts(gn, L._X_CHROMS, "X", limit=10 ** 9)
            self.assertEqual(whole[0], L.SEX_SAMPLE_ROWS + 500)
            # the share is what the ratio needs, and the sample keeps it
            self.assertAlmostEqual(het / n, whole[1] / whole[0], places=2)
            self.assertEqual(L._contig_rows(gn, L._X_CHROMS),      # counts stay exact
                             L.SEX_SAMPLE_ROWS + 500)

    def test_undetermined_signal_with_enough_y_proceeds(self):
        """Why: the gate is the chrY count alone; an ambiguous X signal must not block it."""
        rows = self.MALE + _filler() + [("X", 3_000_000 + i, "A", "G", "0/1") for i in range(20)] \
            + [("1", 5000 + i, "A", "G", "0/1") for i in range(20)]
        p = self.paternal(rows)
        self.assertTrue(p.available)

    def test_no_real_step_loses_marker_names_at_the_limit(self):
        """Why: D12 lowered the per-step limit to make room for the archaic section; a step
        over the limit drops marker names, so the limit must cover every node in the shipped
        tree even with its five longest names and every count at the node's marker total."""
        data = json.loads(_read(SHIPPED_Y))
        worst = 0
        for n in data["nodes"]:
            if not n["markers"]:
                continue
            k = len(n["markers"])
            step = L.YStep(haplogroup=n["name"],
                           derived_markers=sorted(n["markers"], key=len)[-L.Y_STEP_NAMES_MAX:],
                           derived_count=k, derived_called=k, derived_assumed=k,
                           ancestral_count=k, no_call_count=k)
            worst = max(worst, len(step.model_dump_json()))
        self.assertLessEqual(worst, L.Y_STEP_MAX_CHARS)

    # D19: literal anchors, written out rather than read from the bundle. Swapping anc/der on
    # every marker or shifting every position by one left 102 tests green; these two rows are
    # what makes that impossible. M269 (the R1b-defining SNP) and M253 (I1) are the two cases:
    # the GRCh37 reference carries M269's derived base (it sits on the R lineage) and M253's
    # ancestral base.
    Y_ANCHORS = [("M269", "R-M269", 22_739_367, "T", "C", "C"),
                 ("M253", "I1", 15_022_707, "C", "T", "C")]

    def test_shipped_y_bundle_holds_its_anchor_markers_as_published(self):
        """Why: D19 - a bundle nobody tests is a bundle that can silently rot. These two
        markers' positions, alleles and GRCh37 bases are checked against the literature, not
        against the file, so an allele swap or a coordinate shift in the build fails here."""
        L._Y_PATH = SHIPPED_Y
        L._reset_caches()
        y = L._load_y()
        self.assertNotIsInstance(y, str, y)
        by_name = {m["name"]: m for m in y.markers}
        for name, node, pos, anc, der, ref in self.Y_ANCHORS:
            m = by_name.get(name)
            self.assertIsNotNone(m, name)
            self.assertEqual((m["pos"], m["anc"], m["der"], m["ref"]), (pos, anc, der, ref),
                             name)
            self.assertEqual(y.names[m["node"]], node, name)
            self.assertTrue(y.reportable[m["node"]], node)
        # M269's reference base is its derived allele: GRCh37 is itself on the R lineage, so
        # no genome can ever *observe* an M269 derived call. That is why D18 refuses a
        # placement with no observed derived call on the path.
        self.assertEqual(by_name["M269"]["ref"], by_name["M269"]["der"])
        self.assertEqual(by_name["M253"]["ref"], by_name["M253"]["anc"])

    def test_synthetic_path_genome_places_on_the_shipped_bundle(self):
        """Why: D19 - the shipped marker table must actually place a genome, not merely load.
        A genome carrying the derived allele of every observable marker on the root-to-I1
        path must come back as I1, with M253 among the markers that put it there."""
        L._Y_PATH = SHIPPED_Y
        L._reset_caches()
        y = L._load_y()
        target = y.names.index("I1")
        path, i = set(), target
        while i >= 0:
            path.add(i)
            i = y.parents[i]
        rows = [("chrY", m["pos"], m["ref"], m["der"], "1/1")
                for m in y.markers if m["node"] in path and m["ref"] == m["anc"]]
        self.assertGreater(len(rows), 100)
        taken = {m["pos"] for m in y.markers}
        lo, hi = y.mask[0]
        filler = [p for p in range(lo, hi + 1) if p not in taken][:1000]
        rows += [("chrY", p, "A", "G", "1/1") for p in filler]
        p = self.paternal(rows, name="shipped.db")
        self.assertTrue(p.available, p.reason)
        self.assertEqual(p.haplogroup, "I1")
        self.assertEqual(p.label, "I1 or one of its sub-branches")
        self.assertEqual(p.path[-1].haplogroup, "I1")
        self.assertGreaterEqual(p.support.path_called, 1)
        self.assertEqual(p.conflicting_markers_total, 0)
        # the literal M253 row (15,022,707 C>T) is one of the derived calls on I1: drop it
        # and I1's count drops by exactly one
        without = [r for r in rows if r[1] != 15_022_707]
        self.assertEqual(len(without), len(rows) - 1)
        q = self.paternal(without, name="no_m253.db")
        self.assertEqual(q.path[-1].haplogroup, "I1")
        self.assertEqual(q.path[-1].derived_called, p.path[-1].derived_called - 1)

    def test_shipped_y_bundle_structure(self):
        """Why: the shipped marker table must load, meet the build minimums and keep the
        result path within the response budget."""
        L._Y_PATH = SHIPPED_Y
        L._reset_caches()
        y = L._load_y()
        self.assertNotIsInstance(y, str, y)
        self.assertEqual(y.skipped, {})
        self.assertGreaterEqual(sum(y.reportable), B.Y_BUILD_MIN_REPORTABLE_NODES)
        self.assertGreaterEqual(len(y.markers), B.Y_BUILD_MIN_MARKERS)
        self.assertLessEqual(os.path.getsize(SHIPPED_Y), B.Y_BUNDLE_MAX_BYTES)
        self.assertEqual(len(y.mask), 42)
        data = json.loads(_read(SHIPPED_Y))
        self.assertEqual(data["tree_name"], "YFull YTree 14.06.0")
        # D23: the bound that stood here was the pre-D12 300/15,000 pair, which no step or
        # path has been measured against since; the live constants are the only honest check.
        self.assertLessEqual(data["provenance"]["max_path_steps"] * L.Y_STEP_MAX_CHARS,
                             L.Y_PATH_MAX_CHARS)
        self.assertEqual(L.Y_PATH_MAX_CHARS, 10_600)         # D12's measured ceiling
        # D10: depth is decided by the evidence filters, never by the size guard
        self.assertEqual(data["provenance"]["counts"]["size_pruned"], 0)


# ── archaic heritage (temp panel) ─────────────────────────────────────────────────────
def _item(**ov):
    e = {"id": "synthetic_haplo", "title": "Synthetic archaic stretch", "source": "neanderthal",
         "gene": "SYN1",
         "snps": [{"rsid": "rs9100001", "chrom": "3", "pos": 1000, "ref": "T", "alt": "C",
                   "strand": "+", "archaic_allele": "alt"}],
         "sentence": "Tags a synthetic stretch inherited from Neanderthals.",
         "frequency": {"AFR": 0.01, "AMR": 0.05, "EAS": 0.02, "EUR": 0.08, "SAS": 0.3},
         "informative_populations": ["AMR", "EAS", "EUR", "SAS"],
         "evidence": {"archaic_origin": "strong", "phenotype": "moderate", "pmids": ["1001"]},
         "caveats": ["Effects are small."]}
    e.update(ov)
    return e


def _ref_item(**ov):
    return _item(id="synthetic_refarch", title="Reference-is-archaic",
                 snps=[{"rsid": "rs9100002", "chrom": "4", "pos": 2000, "ref": "G", "alt": "A",
                        "strand": "+", "archaic_allele": "ref"}],
                 informative_populations=["EUR"], **ov)


def _two_tag(**ov):
    return _item(id="synthetic_twotag", title="Two-tag haplotype",
                 snps=[{"rsid": "rs9100003", "chrom": "5", "pos": 3000, "ref": "A", "alt": "G",
                        "strand": "+", "archaic_allele": "alt"},
                       {"rsid": "rs9100004", "chrom": "5", "pos": 3500, "ref": "C", "alt": "T",
                        "strand": "+", "archaic_allele": "alt"}], **ov)


def _panel(items):
    return {"schema_version": 1, "panel_version": "test-1", "build": "GRCh37", "items": items}


class ArchaicTests(_Base):
    def arch(self, items, rows, population="EUR", **kw):
        L._ARCHAIC_PATH = self.write("panel.json", _panel(items))
        L._reset_caches()
        self.genome(rows, **kw)
        return self.tool(population)

    def item(self, out, id_):
        return next(i for i in out.archaic.items if i.id == id_)

    def test_contradiction_at_an_archaic_tag_is_not_coverage_confirmed(self):
        for alt, gt, copies in [("C", "0/0", None), ("C", "1/1", None),
                                ("C", "1|0", 1), ("G", "0/0", 1), ("<*>", "0/0", 1)]:
            for rows in permutations([("3", 1000, "T", "C", "0/1"), ("chr3", 1000, "T", alt, gt)]):
                with self.subTest(rows=rows):
                    out = self.arch([_item()], rows, callable=[("3", 1000, 1000, "callable")])
                    tag = self.item(out, "synthetic_haplo")
                    self.assertEqual((tag.copies, tag.basis), (copies, "called" if copies else None))
                    if copies is None:
                        self.assertIn("conflicting", tag.reason)

    def test_zero_one_two_copies(self):
        """Why: the count of the archaic allele is the whole result for an item."""
        for gt, copies in (("0/0", 0), ("0/1", 1), ("1/1", 2)):
            out = self.arch([_item()], [("3", 1000, "T", "C", gt)])
            it = self.item(out, "synthetic_haplo")
            self.assertEqual((it.copies, it.basis, it.determined), (copies, "called", True), gt)
        self.assertEqual(it.status, "You carry two copies of the Neanderthal-origin allele.")

    def test_reference_is_archaic_inversion(self):
        """Why: when GRCh37 carries the archaic base, a missing row on a WGS-like genome
        means two archaic copies, labelled as an assumption."""
        out = self.arch([_ref_item()], [], total_variants=2_000_000, autosomes=True)
        it = self.item(out, "synthetic_refarch")
        self.assertEqual((it.copies, it.basis), (2, "assumed_reference"))
        self.assertIn("inferred from no variant being recorded", it.status)
        out = self.arch([_ref_item()], [("4", 2000, "G", "A", "1/1")])
        self.assertEqual(self.item(out, "synthetic_refarch").copies, 0)

    def test_two_tag_haplotype_counts_once_and_disagreement_is_flagged(self):
        """Why: an item is one haplotype however many tags it lists (no double counting);
        tags that disagree are shown, and the first tag decides."""
        out = self.arch([_two_tag()], [("5", 3000, "A", "G", "0/1"), ("5", 3500, "C", "T", "0/1")])
        it = self.item(out, "synthetic_twotag")
        self.assertEqual(it.copies, 1)
        self.assertEqual([t.copies for t in it.tag_snps], [1, 1])
        self.assertFalse(it.tags_disagree)
        out = self.arch([_two_tag()], [("5", 3000, "A", "G", "0/1"), ("5", 3500, "C", "T", "1/1")])
        it = self.item(out, "synthetic_twotag")
        self.assertEqual(it.copies, 1)
        self.assertTrue(it.tags_disagree)
        self.assertTrue(any("tag variants of this haplotype disagree" in c for c in it.caveats))

    def test_called_tag_outranks_an_assumed_one(self):
        """Why: D16 - the review saw "You do not carry the Neanderthal-origin allele (inferred
        from no variant being recorded at this site)" on a WGS-like genome whose second tag,
        in near-perfect linkage, carried an observed 1/1 call. A confident denial of an
        observed fact is the worst error this tool can make: an observed or coverage-confirmed
        tag decides over an assumed reference."""
        # first tag has no row (assumed reference -> 0 copies), second tag is an observed 1/1
        out = self.arch([_two_tag()], [("5", 3500, "C", "T", "1/1")],
                        total_variants=2_000_000, autosomes=True)
        it = self.item(out, "synthetic_twotag")
        self.assertFalse(it.determined)
        self.assertIsNone(it.copies)
        self.assertNotIn("do not carry", it.status)
        self.assertEqual(it.status, L._ARCH_TAG_CONFLICT_STATUS)
        self.assertIn("observed call that disagrees", it.reason)
        self.assertTrue(it.tags_disagree)
        self.assertEqual([t.copies for t in it.tag_snps], [0, 2])
        # when the observed tag agrees with the assumption, the observed tag is the basis
        out = self.arch([_two_tag()], [("5", 3500, "C", "T", "0/0")],
                        name="agree.db", total_variants=2_000_000, autosomes=True)
        it = self.item(out, "synthetic_twotag")
        self.assertEqual((it.copies, it.determined, it.basis), (0, True, "called"))
        self.assertNotIn("inferred from no variant", it.status)

    def test_a_coverage_confirmed_tag_counts_as_observed(self):
        """Why: D16 names observed *and* coverage-confirmed tags as deciding. Here the first
        tag is outside the track (undetermined) and the second is inside it, so the decision
        must come from the second with basis `coverage_confirmed` - never from an assumption
        (with a track present, `determine_genotype` never assumes at all)."""
        out = self.arch([_two_tag()], [], total_variants=2_000_000, autosomes=True,
                        callable=[("5", 3400, 3600, "callable")])
        it = self.item(out, "synthetic_twotag")
        self.assertEqual((it.copies, it.determined, it.basis), (0, True, "coverage_confirmed"))
        self.assertEqual([t.copies for t in it.tag_snps], [None, 0])
        self.assertFalse(it.tags_disagree)

    def test_undetermined_item_is_listed_with_reason(self):
        """Why: nothing is silently dropped; a not-WGS genome with no row is undetermined,
        never zero copies."""
        out = self.arch([_item()], [("1", 5, "A", "G", "0/1")])
        it = self.item(out, "synthetic_haplo")
        self.assertEqual((it.copies, it.determined), (None, False))
        self.assertEqual(it.status, "Not determined: this site could not be read in this genome.")
        self.assertIn("does not look like a whole genome", it.reason)
        self.assertNotIn("implausible_reference", out.archaic.model_dump_json())

    NOT_INFORMATIVE = ("For this population the item says little: the link between this "
                       "allele and archaic ancestry, and the associations described, were "
                       "established in other populations.")

    def test_frequency_and_informative_population(self):
        """Why: an item's archaic link and associations were established in its informative
        populations; outside them the item says little, and the caveat must say exactly
        that (D13: the old "also common" text was false for alleles rare in that population)."""
        out = self.arch([_item()], [("3", 1000, "T", "C", "0/1")], population="AFR")
        it = self.item(out, "synthetic_haplo")
        self.assertEqual((it.allele_frequency, it.frequency_population,
                          it.informative_in_population), (0.01, "AFR", False))
        self.assertIn(self.NOT_INFORMATIVE, it.caveats)
        self.assertEqual(L._ARCH_NOT_INFORMATIVE, self.NOT_INFORMATIVE)
        out = self.arch([_item()], [("3", 1000, "T", "C", "0/1")], population="eur")
        it = self.item(out, "synthetic_haplo")
        self.assertEqual((it.allele_frequency, it.informative_in_population), (0.08, True))
        self.assertNotIn(self.NOT_INFORMATIVE, it.caveats)
        self.assertEqual(out.population_source, "caller")

    def test_contested_origin_adds_a_caveat(self):
        """Why: a contested archaic origin is shown with its grade and a caveat (D6)."""
        ev = {"archaic_origin": "contested", "phenotype": "moderate", "pmids": ["1"]}
        out = self.arch([_item(evidence=ev)], [("3", 1000, "T", "C", "0/1")])
        it = self.item(out, "synthetic_haplo")
        self.assertEqual(it.evidence.archaic_origin, "contested")
        self.assertTrue(any("contested" in c for c in it.caveats))

    def test_no_aggregate_anywhere(self):
        """Why: D6 forbids any count or percentage of archaic ancestry."""
        out = self.arch([_item(), _ref_item(), _two_tag()],
                        [("3", 1000, "T", "C", "0/1"), ("5", 3000, "A", "G", "1/1")])
        text = out.archaic.model_dump_json()
        for bad in ("percent", "%", "total_copies", "of_"):
            self.assertNotIn(bad, text)
        self.assertIsNone(re.search(r"\bof \d+\b", text))
        self.assertTrue(any("proportion" in c for c in out.archaic.caveats))

    def test_malformed_item_is_skipped_and_noted(self):
        """Why: one bad panel entry must not take down the others, and must be visible."""
        out = self.arch([_item(), _ref_item(source="martian")], [("3", 1000, "T", "C", "0/1")])
        self.assertEqual([i.id for i in out.archaic.items], ["synthetic_haplo"])
        self.assertTrue(any("synthetic_refarch" in n and "bad_source" in n for n in out.notes))

    def test_malformed_tags_and_citations_leave_other_panel_items_available(self):
        tag, evidence = _item()["snps"][0], _item()["evidence"]
        cases = [
            ("bad_snps", _item(snps=[])),
            ("bad_snps", _item(snps=[{}])),
            ("bad_snps.rsid", _item(snps=[dict(tag, rsid="unknown")])),
            ("bad_snps.chrom", _item(snps=[dict(tag, chrom="unknown")])),
            ("bad_snps.alleles", _item(snps=[dict(tag, ref=tag["alt"])])),
            ("bad_snps.strand", _item(snps=[dict(tag, strand="-")])),
            ("bad_snps.archaic_allele", _item(snps=[dict(tag, archaic_allele="both")])),
            ("bad_evidence", _item(evidence={})),
            ("bad_evidence", _item(evidence=dict(evidence, phenotype="unknown-grade"))),
            ("bad_pmids", _item(evidence=dict(evidence, pmids=["11", "11"]))),
            ("bad_caveats", _item(caveats=[" "])),
            ("bad_curator_note", _item(curator_note=" ")),
        ]
        for reason, broken in cases:
            with self.subTest(reason=reason, broken=broken):
                out = self.arch([broken, _item()], [("3", 1000, "T", "C", "0/1")])
                self.assertEqual([(i.id, i.copies) for i in out.archaic.items],
                                 [("synthetic_haplo", 1)])
                self.assertTrue(any(note.endswith("): " + reason) for note in out.notes), out.notes)

    def test_missing_panel_file_is_unavailable_and_population_still_set(self):
        """Why: a missing panel is a server fault reported per section; the other sections
        and the resolved population are unaffected."""
        L._ARCHAIC_PATH = os.path.join(self.tmp, "absent.json")
        L._reset_caches()
        self.genome([("chrM", 73, "A", "G", "1/1")])
        out = self.tool("SAS")
        self.assertFalse(out.archaic.available)
        self.assertEqual(out.archaic.reason, "the archaic-allele panel is not available on this server")
        self.assertEqual((out.population, out.population_source), ("SAS", "caller"))
        self.assertTrue(out.maternal.available or out.maternal.reason)

    def test_caller_population_wins_and_invalid_code_is_an_error(self):
        """Why: the inference can be wrong, so the caller's value wins; a bad code fails loud."""
        L._ARCHAIC_PATH = self.write("panel.json", _panel([_item()]))
        self.genome([("3", 1000, "T", "C", "0/1")])
        with mock.patch.object(L, "infer_population",
                               return_value=mock.Mock(superpopulation="AFR")) as infer:
            inferred = self.tool()
            self.assertEqual(inferred.population, "AFR")
            self.assertEqual(inferred.population_source, "inferred")
            self.assertEqual(self.tool("EAS").population, "EAS")
        infer.assert_called_once_with()
        err = run(L.lineage(population="EURO"))
        self.assertIsInstance(err, ErrorOut)
        self.assertIn("AFR, AMR, EAS, EUR, SAS", err.message)

    def test_an_oversize_panel_is_admitted_whole_and_shed_at_response_time(self):
        """Why: D27 - the section budget used to be enforced when the panel loaded, against
        each item's worst case, so the bound decided which items existed rather than which
        ones fitted this response: any new section in `lineage()` would have deleted archaic
        items from *every* call, silently and for everyone. Loading now admits every valid
        item, and only a response that really is over budget sheds items from the end, with
        the note that names them."""
        long = "x" * 199
        items = [_item(id=f"item_{i:03d}", title="T" * 80, sentence="S" * 239 + ".",
                       caveats=[long] * 5,
                       snps=[{"rsid": f"rs{9200000 + i * 10 + k}", "chrom": "6",
                              "pos": 10_000 + i * 10 + k, "ref": "A", "alt": "G", "strand": "+",
                              "archaic_allele": "alt"} for k in range(6)],
                       evidence={"archaic_origin": "contested", "phenotype": "none",
                                 "pmids": [str(10 ** 7 + k) for k in range(8)]})
                 for i in range(30)]
        L._ARCHAIC_PATH = self.write("panel.json", _panel(items))
        L._reset_caches()
        self.assertEqual(len(L._load_archaic().items), 30)       # all admitted
        self.assertEqual(L._load_archaic().skipped, [])
        # The shed is what is under test, so the budget is pinned here rather than
        # inherited: these 30 items fit the 100k default, and the assertions below
        # would stop exercising the shed at all.
        with mock.patch.dict(os.environ, {"GENOSCOPE_MAX_RESPONSE_CHARS": "50000"}):
            out = self.arch(items, [])
            shown = len(out.archaic.items)
        self.assertLess(shown, 30)                               # shed to fit
        self.assertLessEqual(len(out.model_dump_json()), config.max_response_chars())
        self.assertTrue(out.truncated)
        line = next(n for n in out.notes if "dropped to fit" in n)
        self.assertIn(f"{30 - shown} archaic items", line)
        self.assertIn(f"item_{shown:03d}", line)                 # dropped from the end
        self.assertEqual([i.id for i in out.archaic.items],
                         [f"item_{i:03d}" for i in range(shown)])

    SHIPPED_IDS = ["chr3_covid_haplotype", "oas_haplotype", "pgr_v660l", "scn9a_nav17",
                   "slc16a11_haplotype", "tlr_cluster", "tbx15_wars2", "bnc2_tanning",
                   "bnc2_second_haplotype", "mc1r_region_haplotype", "slc24a4_hair",
                   "asb1_chronotype", "dbh_smoking"]

    def test_shipped_archaic_panel_loads_every_verified_item(self):
        """Why: D12/D27 - all 13 verified items are shown, none may fail the schema, and an
        ordinary call keeps every one of them: no budget or accounting change may drop an
        item from a response that fits."""
        L._ARCHAIC_PATH = SHIPPED_ARCHAIC
        L._reset_caches()
        p = L._load_archaic()
        self.assertIsNone(p.fatal)
        self.assertEqual(p.skipped, [])
        self.assertEqual([e["id"] for e in p.items], self.SHIPPED_IDS)
        self.genome([("3", 45_864_732, "T", "C", "0/1")])
        out = self.tool("EUR")
        self.assertEqual([i.id for i in out.archaic.items], self.SHIPPED_IDS)
        self.assertFalse(out.truncated)
        self.assertLessEqual(len(out.model_dump_json()), config.max_response_chars())

    # D25: the one place the shipped panel is allowed to differ from the verified record,
    # because D14 forbids calling this item's allele Neanderthal-origin.
    TITLE_DIVERGENCE = {"tlr_cluster": "Archaic-like immune-sensor genes (TLR6-TLR1-TLR10)"}
    SOURCE_DIVERGENCE = {"tlr_cluster": "archaic_unspecified"}

    def test_shipped_panel_matches_the_verified_record_field_by_field(self):
        """Why: D19 - flipping the reference-is-archaic flag on an item left 102 tests green.
        Every shipped site, allele, archaic allele, frequency and PMID is compared with
        specs/lineage/archaic.verified.json, and the only permitted divergences are D14's
        source and D25's title, both named here so a rebuild cannot restore them quietly."""
        verified = json.loads(_read(os.path.join(ROOT, "specs", "lineage",
                                                 "archaic.verified.json")))
        self.assertEqual(verified["build"], "GRCh37")
        self.assertEqual(verified["strand"], "plus")
        v = {i["id"]: i for i in verified["items"]}
        panel = json.loads(_read(SHIPPED_ARCHAIC))
        self.assertEqual(panel["build"], "GRCh37")
        keep = [i["id"] for i in verified["items"]
                if i["verdict"] in ("keep", "keep_corrected")]
        self.assertEqual([i["id"] for i in panel["items"]], keep)   # D6: exactly these
        for item in panel["items"]:
            src = v[item["id"]]
            with self.subTest(item["id"]):
                self.assertEqual(item["source"],
                                 self.SOURCE_DIVERGENCE.get(item["id"], src["source"]))
                self.assertEqual(item["title"],
                                 self.TITLE_DIVERGENCE.get(item["id"], src["title"]))
                self.assertEqual({k: v2 for k, v2 in src["frequency"].items()
                                  if k != "source"}, item["frequency"])
                pmids = list(dict.fromkeys(src["evidence"]["origin_pmids"]
                                           + src["evidence"]["effect_pmids"]))
                self.assertEqual(item["evidence"]["pmids"], pmids)
                tags = {t["rsid"]: t for t in [src["tag"]] + (src.get("other_tags") or [])}
                self.assertEqual(item["snps"][0]["rsid"], src["tag"]["rsid"])  # primary first
                for snp in item["snps"]:
                    t = tags[snp["rsid"]]
                    self.assertEqual((snp["chrom"], snp["pos"], snp["ref"], snp["alt"]),
                                     (t["chrom"], t["pos"], t["ref"], t["alt"]))
                    self.assertEqual(snp["strand"], "+")
                    # the inversion flag: which of ref/alt is the archaic base
                    self.assertEqual(snp["archaic_allele"],
                                     "ref" if t["reference_is_archaic"] else "alt")
                    self.assertEqual(t[snp["archaic_allele"]], t["archaic_allele"])

    def test_no_aggregate_or_forbidden_word_in_the_shipped_panel_or_refusals(self):
        """Why: D23 - the no-aggregate and forbidden-word scans ran over fixtures only, so
        neither the shipped panel text nor the texts the tool refuses with was ever scanned.
        D6 forbids any tally or percentage of archaic ancestry in what the person is shown,
        and D8 forbids any word about sex or gender anywhere in the paternal section."""
        L._ARCHAIC_PATH = SHIPPED_ARCHAIC
        L._reset_caches()
        self.genome([("3", 45_864_732, "T", "C", "0/1")])
        out = self.tool("EUR")
        self.assertTrue(out.archaic.available, out.archaic.reason)
        self.assertEqual(len(out.archaic.items), 13)
        text = out.archaic.model_dump_json()
        for bad in ("percent", "%", "total_copies", "of_"):
            self.assertNotIn(bad, text)
        self.assertIsNone(re.search(r"\bof \d+\b", text))
        self.assertIsNone(re.search(r"\b\d+ of \d+\b", text))
        self.assertIsNone(FORBIDDEN.search(text), FORBIDDEN.search(text))
        # curator notes are maintainer-only and do carry percentages: they must never be
        # emitted, which is why the scan above is clean
        self.assertIn("%", _read(SHIPPED_ARCHAIC))
        self.assertNotIn("curator_note", text)
        # every refusal text the module can produce, scanned directly
        chk0 = L.YCheck(y_detected=False, y_calls=0, y_calls_min=summary_checks.Y_CALLS_MALE_MIN)
        chk1 = L.YCheck(y_detected=False, y_calls=500, y_calls_min=summary_checks.Y_CALLS_MALE_MIN)
        st = L.YStats(markers_in_bundle=24_625, derived=160, ancestral=4, no_call=24_461)
        walk = {"walked_path": [0], "counts": [(160, 4, 0)]}
        refusals = [L._paternal_reason_no_y(chk0, True), L._paternal_reason_no_y(chk0, False),
                    L._paternal_reason_no_y(chk1, True), L._paternal_reason_no_y(chk1, False),
                    L._paternal_reason_unsupported(st, walk),
                    L._paternal_reason_no_observed_call(st, 3),
                    *finer_ancestry.FIXED_UNAVAILABLE_REASONS,
                    L.MT_UNVERIFIED_REFERENCE_CAVEAT]
        for r in refusals:                       # D8: not a word about sex or gender
            self.assertIsNone(FORBIDDEN.search(r), r)
            self.assertNotIn("%", r)
        for r in (L._ARCH_UNAVAILABLE, L._ARCH_TAG_CONFLICT_REASON,     # D6: no archaic tally
                  L._ARCH_TAG_CONFLICT_STATUS, L._ARCH_SECTION_CAVEAT,
                  L._ARCH_CONTESTED, L._ARCH_DISAGREE, L._ARCH_NOT_INFORMATIVE,
                  L._ARCH_UNDETERMINED_STATUS, *L._ARCH_REASON_TEXT.values()):
            self.assertIsNone(FORBIDDEN.search(r), r)
            self.assertNotIn("%", r)
            self.assertIsNone(re.search(r"\bof \d+\b", r), r)

    # every code-built string the archaic section can emit, by name. D27 removed the per-item
    # worst-case accounting (D12's), which was what measured them; the tool-level worst case
    # now charges the longest string of each kind, so this inventory must stay complete.
    ARCH_STRING_CONSTANTS = {
        "_ARCH_ASSUMED", "_ARCH_CONTESTED", "_ARCH_DISAGREE", "_ARCH_NOT_INFORMATIVE",
        "_ARCH_ORIGIN_WORD", "_ARCH_REASON_TEXT", "_ARCH_SECTION_CAVEAT",
        "_ARCH_TAG_CONFLICT_REASON", "_ARCH_TAG_CONFLICT_STATUS", "_ARCH_UNAVAILABLE",
        "_ARCH_UNDETERMINED_STATUS"}

    def test_the_longest_archaic_string_of_each_kind_is_the_one_measured(self):
        """Why: D27 - with no per-item accounting, the response budget is proved by the
        tool-level worst case, which charges one reason, one status and the code-added
        caveats. That only bounds the section if the strings it charges really are the
        longest of their kinds, and if no new string appears unnoticed."""
        prose = {n for n in dir(L) if n.startswith("_ARCH_")
                 and isinstance(getattr(L, n), (str, dict))}      # not the schema tokens
        self.assertEqual(prose, self.ARCH_STRING_CONSTANTS)       # a new one lands here first
        reasons = {**L._ARCH_REASON_TEXT, "_ARCH_TAG_CONFLICT_REASON":
                   L._ARCH_TAG_CONFLICT_REASON}
        self.assertEqual(max(reasons, key=lambda k: len(reasons[k])),
                         "_ARCH_TAG_CONFLICT_REASON")     # D16's, charged in the worst case
        statuses = {L._status_text(c, s, a): (c, s, a)
                    for c in (0, 1, 2) for a in (True, False)
                    for s in ("neanderthal", "denisovan", "archaic_unspecified")}
        statuses[L._ARCH_UNDETERMINED_STATUS] = "undetermined"
        statuses[L._ARCH_TAG_CONFLICT_STATUS] = "tag_conflict"
        self.assertEqual(statuses[max(statuses, key=len)], (2, "neanderthal", True))
        self.assertLess(len(L._ARCH_TAG_CONFLICT_STATUS), len(max(statuses, key=len)))


# ── tool level ────────────────────────────────────────────────────────────────────────
class ToolTests(_Base):
    def test_missing_panels_keep_section_defaults_and_y_check(self):
        """Why: a missing panel must not look like a negative result or hide the Y check."""
        self.genome([])
        L._MT_PATH, L._Y_PATH, L._ARCHAIC_PATH = [
            os.path.join(self.tmp, name) for name in ("mt", "y", "archaic")]
        out = run(L.lineage(population=" eur "))
        self.assertEqual((out.population, out.population_source, out.notes), ("EUR", "caller", []))
        self.assertEqual(out.maternal, L.MaternalSection(
            reason="the mitochondrial tree bundle (lineage_mt.json) is not available on this server"))
        self.assertEqual(out.paternal, L.PaternalSection(
            reason="the paternal-line marker bundle (lineage_y.json) is not available on this server",
            y_check=L.YCheck(y_detected=False, y_calls=0, y_calls_min=1000)))
        self.assertEqual(out.archaic, L.ArchaicSection(
            reason="the archaic-allele panel is not available on this server"))
        self.assertEqual(out.finer_ancestry, L.FinerAncestrySection(
            reason=finer_ancestry.REASON_NOT_INSTALLED))

    def test_first_invalid_field_wins_and_only_valid_items_reserve_sites(self):
        """Why: operators need the same first repair to make for each broken bundle."""
        self.genome([("3", 1000, "T", "C", "0/1")])
        mt, _ = B.build_mt(_tiny_files(), expected=_NO_EXPECT)
        mt.update(weights={"100G": True}, rules=[[[], []]], nodes=[None])
        y = dict(_y_bundle(), callable_mask=[[True, 1]], nodes=[None])
        L._MT_PATH = self.write("mt.json", mt)
        L._Y_PATH = self.write("y.json", y)
        L._ARCHAIC_PATH = self.write("panel.json", _panel([
            _item(id="broken", snps=[dict(_item()["snps"][0], pos=True, strand="-")],
                  frequency={}),
            _item(sentence="", caveats=[]), _item(), _item(), _item(id="duplicate")]))
        out = run(L.lineage(population="EUR"))
        self.assertTrue(out.maternal.reason.endswith("invalid: weight '100G'"))
        self.assertTrue(out.paternal.reason.endswith("invalid: callable_mask malformed"))
        self.assertEqual([(i.id, i.copies) for i in out.archaic.items], [("synthetic_haplo", 1)])
        self.assertEqual(out.notes, [
            "4 archaic panel items skipped as malformed (broken, synthetic_haplo, "
            "synthetic_haplo, duplicate): bad_sentence, bad_snps.pos, duplicate_id, duplicate_site"])
        L._reset_caches()
        self.write("mt.json", dict(mt, weights={}))
        self.write("y.json", dict(y, callable_mask=MASK))
        out = run(L.lineage(population="EUR"))
        self.assertTrue(out.maternal.reason.endswith("invalid: rule 0"))
        self.assertTrue(out.paternal.reason.endswith("invalid: node 0"))

    def test_filtered_y_rows_and_split_calls_keep_their_own_classification(self):
        """Why: a dropped row cannot take a usable sibling's place or lower its quality."""
        self.genome(_filler() + [_der("a1", filt="FAIL", dp=1),
                                ("chrY", M["a1"][1], "C", "G", "0/0", "PASS", 1, 1),
                                _der("a1"), _der("a2")])
        L._Y_PATH = self.write("y.json", _y_bundle())
        p = run(L.lineage(population="EUR")).paternal
        self.assertEqual(p.haplogroup, "A")
        self.assertEqual(p.path[-1].derived_markers, ["a1", "a2"])
        self.assertEqual(p.stats.low_confidence_rows, 0)
        self.assertEqual(p.stats.nonhet_calls_in_mask, 1002)

    def test_finer_ancestry_without_a_panel_says_so_and_claims_nothing(self):
        """Why: the panel is a separate download (D7/D14), so until it is installed the
        section must say that plainly and leave every other field empty rather than offer a
        regional guess."""
        self.genome([("chrM", 73, "A", "G", "1/1")])
        f = self.tool().finer_ancestry
        self.assertFalse(f.available)
        self.assertEqual(f.reason, finer_ancestry.REASON_NOT_INSTALLED)
        # the stream's fields are additive (specs/finer-ancestry/spec.md section 3): the
        # section's own earlier names stay, and every new one is at its default here.
        s4 = {"available", "reason", "caveats", "method", "resolution",
              "nearest_populations", "accuracy_note"}
        added = {"status", "status_reason", "group", "group_label", "confidence",
                 "between_or_outside_reference_groups", "closest_mixture",
                 "markers_in_panel", "markers_used", "markers_missed", "accuracy",
                 "statements", "provenance"}
        self.assertEqual(set(f.model_dump()), s4 | added)
        for name in added:
            self.assertIn(getattr(f, name), (None, [], {}), name)

    def test_one_section_raising_never_fails_the_tool(self):
        """Why: each section is independent; a bug in one must leave the others intact and
        be visible in notes."""
        self.genome([("chrM", 73, "A", "G", "1/1")])
        names = {"maternal": "_section_maternal", "paternal": "_section_paternal",
                 "archaic": "_section_archaic", "finer_ancestry": "_section_finer_ancestry"}
        base = self.tool()
        for sec, fn in names.items():
            with mock.patch.object(L, fn, side_effect=RuntimeError("boom")):
                out = self.tool()
            self.assertIsInstance(out, L.LineageOut)
            self.assertEqual(getattr(out, sec).reason,
                             "this section could not be computed (RuntimeError)")
            self.assertIn(f"{sec} section failed: RuntimeError", out.notes)
            for other in set(names) - {sec}:
                self.assertEqual(getattr(out, other), getattr(base, other), (sec, other))

    def test_population_inference_failure_is_noted(self):
        """Why: missing frequencies must be explained, never silent."""
        self.genome([("chrM", 73, "A", "G", "1/1")])
        with mock.patch.object(L, "infer_population", side_effect=RuntimeError("x")) as infer:
            out = self.tool()
        infer.assert_called_once_with()
        self.assertIsNone(out.population)
        self.assertTrue(any("population could not be inferred" in n for n in out.notes))

    def test_no_genome_is_a_structured_error_through_the_mcp_layer(self):
        """Why: FastMCP validates the return against the annotation; the structured error
        must reach the model, not turn into a ToolError."""
        os.environ["GENOME_DB"] = os.path.join(self.tmp, "nope.db")
        self.assertIsInstance(run(L.lineage()), ErrorOut)
        res = run(mcp.call_tool("lineage", {}))
        payload = res[1] if isinstance(res, tuple) else res
        payload = payload.get("result", payload) if isinstance(payload, dict) else payload
        self.assertTrue(payload["error"])
        self.assertEqual(payload["error_type"], "not_found")
        res = run(mcp.call_tool("lineage", {"population": "XYZ"}))
        payload = res[1] if isinstance(res, tuple) else res
        payload = payload.get("result", payload) if isinstance(payload, dict) else payload
        self.assertTrue(payload["error"])

    def test_many_malformed_items_keep_notes_bounded(self):
        """Why: notes are at most 10 lines of at most 200 characters, and the skipped total
        is still stated."""
        items = [_item(id=f"bad_item_number_{i:03d}", source="nope") for i in range(40)]
        L._ARCHAIC_PATH = self.write("panel.json", _panel(items + [_item()]))
        self.genome([("3", 1000, "T", "C", "0/1")])
        out = self.tool()
        self.assertLessEqual(len(out.notes), 10)
        self.assertTrue(all(len(n) <= 200 for n in out.notes))
        line = next(n for n in out.notes if "skipped as malformed" in n)
        self.assertTrue(line.startswith("40 archaic panel items"))
        self.assertIn("more", line)

    def test_next_entries_follow_their_conditions_and_execute(self):
        """Why: `next` strings are calls the model will make; each must be a real tool call
        that runs, offered only when its condition holds."""
        paths = td.build_world(os.path.join(self.tmp, "w"))
        tools_ = {"lineage": L.lineage, "infer_ancestry": infer_ancestry,
                  "genome_summary": genome_summary, "discover": discover}

        def exec_hook(s):
            call = ast.parse(s, mode="eval").body
            self.assertIn(call.func.id, tools_, s)
            return run(tools_[call.func.id](**{k.arg: ast.literal_eval(k.value)
                                               for k in call.keywords}))
        with td.use(paths):
            out = self.tool()
            self.assertEqual(out.next, ["infer_ancestry()", "genome_summary()",
                                        "discover(lens='fun')"])
            for s in out.next:
                self.assertNotIsInstance(exec_hook(s), ErrorOut, s)
            self.assertNotIn("infer_ancestry()", self.tool("EUR").next)
            with mock.patch.object(L, "has_pop_freq", return_value=False) as has_freq:
                self.assertNotIn("infer_ancestry()", self.tool().next)
            has_freq.assert_called_once_with()
            with mock.patch.object(L, "load_panel", return_value=mock.Mock(traits=[])) as load:
                self.assertNotIn("discover(lens='fun')", self.tool().next)
            load.assert_called_once_with()
            # D23: every genome in this test had no Y, so the `genome_summary()` condition
            # (offered only to show the numbers behind a missing Y signal) was always true
            # and could not fail. A genome whose Y is detected must not get the entry.
            with mock.patch.object(L, "_y_check", return_value=L.YCheck(
                    y_detected=True, y_calls=5000, y_calls_min=summary_checks.Y_CALLS_MALE_MIN)):
                withy = self.tool()
            self.assertTrue(withy.paternal.y_check.y_detected)
            self.assertNotIn("genome_summary()", withy.next)

    def _max_numbers(self, caveats):
        """Every count in a code-built caveat at five digits (16,569 chrM positions)."""
        return [re.sub(r"\d+", "99999", c) for c in caveats]

    def _maternal_caveats(self):
        """Every maternal caveat the code can produce, from a stress genome on the shipped
        tree (the missing-list truncation, which needs >50 missing, from `_cap` itself)."""
        t = _mt()
        E = set(_expected(t, "L0a1"))
        snvs = sorted(x for x in E if re.fullmatch(r"\d+[ACGT]", x))
        rows = _rows_from_tokens(E - set(snvs[:3]), t.rcrs)              # 3 missing
        free = [p for p in range(1, 16570) if p != 3107
                and all(f"{p}{b}" not in t.weights for b in "ACGT")
                and not any(_tok_pos(x) == p for x in E)]
        for p in free[:60]:                                              # 60 private
            rows.append(_mrow(p, t.rcrs[p - 1], "G" if t.rcrs[p - 1] != "G" else "T"))
        for p in free[60:115]:                                           # 55 heterozygous
            rows.append(_mrow(p, t.rcrs[p - 1], "G" if t.rcrs[p - 1] != "G" else "T", "0/1"))
        p = free[115]
        rows.append(_mrow(p, t.rcrs[p - 1], "G" if t.rcrs[p - 1] != "G" else "T", "2/2"))
        for p in free[116:118]:                                          # 2 REF mismatches
            rows.append(_mrow(p, next(b for b in "ACGT" if b != t.rcrs[p - 1]), "A"))
        rows[0] = dict(rows[0], dp=3)                                    # low confidence
        # unverified_reference: D20's cap, which any chip-like upload also receives
        sec = L.maternal_from_rows(rows, t, unverified_reference=True)
        self.assertTrue(sec.available, sec.reason)
        self.assertEqual(sec.confidence, "low")
        caveats = list(sec.caveats)
        L._cap(list(range(99999)), L.MT_LIST_MAX, "missing expected mutations", caveats)
        self.assertEqual(len(caveats), 12, caveats)          # every producer fired once
        return self._max_numbers(caveats)

    def _paternal_caveats(self):
        """Every paternal caveat the code can produce, from two miniature-bundle genomes."""
        big = [(f"k{i}", 3_010_000 + i, "C", "C", "T") for i in range(60)] + \
              [(f"j{i}", 3_020_000 + i, "T", "C", "T") for i in range(55)]
        nodes = [("Y-Adam", -1, False, []), ("K", 0, True, big),
                 ("K1", 1, True, [("m1", 3_030_001, "C", "C", "T"),
                                  ("m2", 3_030_002, "C", "C", "T"),
                                  ("m3", 3_030_003, "T", "C", "T")])]     # m3: assumed
        L._Y_PATH = self.write("ywc.json", _y_bundle(nodes))
        L._reset_caches()
        rows = [("chrY", 3_010_000 + i, "C", "T", "1/1") for i in range(60)] + \
               [("chrY", 3_020_000 + i, "T", "C", "1/1") for i in range(55)] + \
               [("chrY", 3_030_001, "C", "T", "1/1", "PASS", 3, 5),
                ("chrY", 3_030_002, "C", "T", "1/1"), ("chrY", 3_000_999, "A", "G", "0/1")]
        self.genome(rows + _filler(), name="ywc1.db", total_variants=2_000_000, autosomes=True)
        first = self.tool().paternal
        # the all-assumed result node (D18 refuses a path with no observed call at all, so
        # the observable node R sits above the assumed-only R1 that gets reported)
        # node names K/K1 again, so the "no marker below" caveat is one text, not two
        L._Y_PATH = self.write("ywc2.json", _y_bundle([
            ("Y-Adam", -1, False, []), ("K", 0, True, PaternalTests.R_OBSERVABLE),
            ("K1", 1, True, PaternalTests.R1_ASSUMED)]))
        L._reset_caches()
        self.genome([_der_row(m) for m in PaternalTests.R_OBSERVABLE] + _filler(),
                    name="ywc2.db", total_variants=2_000_000, autosomes=True)
        second = self.tool().paternal
        self.assertEqual(second.support.result_called, 0, second.reason)
        caveats = list(dict.fromkeys(self._max_numbers(first.caveats + second.caveats)))
        self.assertEqual(len(caveats), 8, caveats)           # every producer fired once
        return caveats

    def test_worst_case_response_fits_the_budget(self):
        """Why: `Capped.cap()` is a no-op here, so the module's own bounds must hold the
        response under the limit in the worst case they allow. Built from the real bounds:
        the shipped trees' longest paths (mtDNA names, Y `max_path_steps` of maximal steps),
        50 entries per list at their maximal size, every code-built caveat with five-digit
        counts, 40 maximal archaic items with every code-added string at its longest variant,
        10 notes of 200 chars and three `next` calls. Since D27 the archaic items are the one
        sheddable part, so what has to fit is everything else - with room beside it for the
        items and for a section a later stream adds."""
        t = _mt()

        def path_of(i):
            out = []
            while i >= 0:
                out.append(t.names[i])
                i = t.parents[i]
            return out[::-1]
        mt_path = max((path_of(i) for i in range(len(t.names))), key=lambda p: len(json.dumps(p)))
        self.assertLessEqual(len(mt_path), L.MT_MAX_PATH)
        tok = "16569.999A" + "x" * 10                        # the spec's 20-char token bound
        uc = L.UncertainCall(position=16569, ref="A" * 10, alt="C" * 10, gt="0/1/2/3")
        name30 = max(t.names, key=len)
        maternal = L.MaternalSection(
            available=True, haplogroup=name30, score=0.999, confidence="moderate",
            path=mt_path, runner_up=L.RunnerUp(haplogroup=name30, score=0.999),
            supporting=[tok] * 50, supporting_total=99999, missing_expected=[tok] * 50,
            missing_expected_total=99999, private_mutations=[tok] * 50,
            private_mutations_total=99999,
            profile=L.ProfileStats(**{k: 99999 for k in L.ProfileStats.model_fields}),
            uncertain_heterozygous=[uc] * 50, tree="PhyloTree Build 17.3",
            caveats=self._maternal_caveats())
        step = L.YStep(haplogroup="R-" + "Y" * 28, derived_count=999, derived_called=999,
                       derived_assumed=999, ancestral_count=999, no_call_count=999)
        while len(step.model_dump_json()) < L.Y_STEP_MAX_CHARS:       # fill to the limit
            room = L.Y_STEP_MAX_CHARS - len(step.model_dump_json()) - 3
            step.derived_markers.append("M" * max(1, min(30, room)))
        self.assertEqual(len(step.model_dump_json()), L.Y_STEP_MAX_CHARS)   # a maximal step
        steps = json.loads(_read(SHIPPED_Y))["provenance"]["max_path_steps"]
        self.assertLessEqual(steps * L.Y_STEP_MAX_CHARS, L.Y_PATH_MAX_CHARS)
        cm = L.ConflictingMarker(marker="M" * 30, haplogroup="R-" + "Y" * 28, position=59_999_999)
        paternal = L.PaternalSection(
            available=True, haplogroup="R-" + "Y" * 28, label="R-" + "Y" * 28 + " or one of its "
            "sub-branches", path=[step] * steps, conflicting_markers=[cm] * 50,
            conflicting_markers_total=99999, confidence="moderate",
            y_check=L.YCheck(y_detected=True, y_calls=9999999, y_calls_min=1000,
                             x_het_ratio=0.123, x_het_ratio_basis="sampled"),
            stats=L.YStats(**{k: 99999 for k in L.YStats.model_fields}),
            support=L.YSupport(**{k: 99999 for k in L.YSupport.model_fields}),
            tree="YFull YTree 14.06.0", caveats=self._paternal_caveats())
        long = "x" * 200
        big = [_item(id=f"item_{i:03d}", title="T" * 80, sentence="S" * 239 + ".",
                     caveats=[long] * 5,
                     snps=[{"rsid": f"rs{9200000 + i * 10 + k}", "chrom": "6",
                            "pos": 10_000 + i * 10 + k, "ref": "A", "alt": "G", "strand": "+",
                            "archaic_allele": "alt"} for k in range(6)],
                     evidence={"archaic_origin": "contested", "phenotype": "none",
                               "pmids": [str(10 ** 7 + k) for k in range(8)]})
               for i in range(40)]
        L._ARCHAIC_PATH = self.write("panel.json", _panel(big))
        L._reset_caches()
        self.genome([], name="empty.db")
        budget = config.max_response_chars()
        os.environ["GENOSCOPE_MAX_RESPONSE_CHARS"] = "1000000"   # the unshed section
        try:
            real = self.tool("EUR")
        finally:
            del os.environ["GENOSCOPE_MAX_RESPONSE_CHARS"]
        self.assertEqual(config.max_response_chars(), budget)
        archaic = real.archaic
        self.assertEqual(len(archaic.items), 40)        # D27: all admitted at load
        longest_status = max((L._status_text(c, s, a) for c in (0, 1, 2) for a in (True, False)
                              for s in ("neanderthal", "denisovan", "archaic_unspecified")),
                             key=len)
        for it in archaic.items:      # maximal code-built strings on every item
            it.reason = max([*L._ARCH_REASON_TEXT.values(), L._ARCH_TAG_CONFLICT_REASON], key=len)
            it.status = longest_status
            it.caveats = it.caveats + [L._ARCH_CONTESTED, L._ARCH_DISAGREE, L._ARCH_NOT_INFORMATIVE]
            it.tags_disagree = True
        # D34: the finer-ancestry section has arrived, so the worst case is its own measured
        # worst case, not the 8,000-character reservation this test used to hold open.
        finer = L.FinerAncestrySection(**finer_ancestry.worst_case_fields())
        out = L.LineageOut(maternal=maternal, paternal=paternal, archaic=archaic,
                           finer_ancestry=finer, population="EUR",
                           population_source="caller", notes=["n" * 200] * 10,
                           next=["infer_ancestry()", "genome_summary()", "discover(lens='fun')"])
        item_max = max(len(i.model_dump_json()) for i in archaic.items) + 1
        # the part no shedding can reach: everything but the archaic items
        fixed = out.model_copy(deep=True)
        fixed.archaic.items = []
        base = len(fixed.model_dump_json())
        print(f"\nworst-case lineage response: non-sheddable {base} chars of {budget} "
              f"(maternal {len(maternal.model_dump_json())}, paternal "
              f"{len(paternal.model_dump_json())}, archaic frame "
              f"{len(fixed.archaic.model_dump_json())}, finer_ancestry "
              f"{len(finer.model_dump_json())}, largest archaic item {item_max}); "
              f"room left {budget - base}")
        self.assertLessEqual(base, budget)
        # D27/D34: the finer section is inside `base`, so this is the same guarantee as
        # before - an ordinary response keeps at least one archaic item beside it
        self.assertLessEqual(base + item_max, budget)
        self.assertLessEqual(len(finer.model_dump_json()),
                             finer_ancestry.FINER_SECTION_MAX_CHARS)
        # the full worst case is over budget by construction; shedding must return a result
        shed = L._enforce_budget(out, ["n" * 200] * 10)
        self.assertNotIsInstance(shed, ErrorOut)
        self.assertLessEqual(len(shed.model_dump_json()), budget)
        self.assertGreater(len(shed.archaic.items), 0)
        self.assertLessEqual(len(real.model_dump_json()), budget)
        # D34: only archaic items are sheddable, so the finer section - whose sentences are
        # mandatory (D2) - comes through untouched, and the dropped items are named
        self.assertEqual(shed.finer_ancestry, finer)
        self.assertEqual(shed.truncation,
                         "archaic items dropped to fit the response size limit")

    def test_last_guard_trims_archaic_items_and_says_so(self):
        """Why: an over-budget result is never returned silently; the note is measured too."""
        items = [_item(id=f"item_{i:03d}",
                       snps=[{"rsid": f"rs{9300000 + i}", "chrom": "7", "pos": 50_000 + i,
                              "ref": "A", "alt": "G", "strand": "+", "archaic_allele": "alt"}])
                 for i in range(10)]
        L._ARCHAIC_PATH = self.write("panel.json", _panel(items))
        self.genome([])
        full = self.tool("EUR")
        budget = len(full.model_dump_json()) - 1500
        os.environ["GENOSCOPE_MAX_RESPONSE_CHARS"] = str(budget)
        out = run(L.lineage(population="EUR"))
        self.assertLess(len(out.archaic.items), 10)
        self.assertLessEqual(len(out.model_dump_json()), budget)
        self.assertTrue(any("dropped to fit the response size limit" in n for n in out.notes))
        self.assertTrue(out.truncated)
        self.assertFalse(full.truncated)

    def test_over_budget_is_a_structured_error_not_a_truncated_result(self):
        """Why: D22 - with a smaller configured budget the tool returned 11,295 characters,
        dropped all 13 archaic items and still said `truncated: true`, as though it had fitted.
        When the shrink loop runs out of items the response is over budget, so the only honest
        answer is the `response_too_large` error - and because a raw ErrorOut return would
        become a ToolError, it is checked through mcp.call_tool."""
        items = [_item(id=f"item_{i:03d}",
                       snps=[{"rsid": f"rs{9300000 + i}", "chrom": "7", "pos": 50_000 + i,
                              "ref": "A", "alt": "G", "strand": "+", "archaic_allele": "alt"}])
                 for i in range(5)]
        L._ARCHAIC_PATH = self.write("panel.json", _panel(items))
        self.genome([])
        full = self.tool("EUR")
        no_items = full.model_copy(deep=True)
        no_items.archaic.items = []
        floor = len(no_items.model_dump_json())
        self.assertGreater(len(full.model_dump_json()), floor)
        os.environ["GENOSCOPE_MAX_RESPONSE_CHARS"] = str(floor - 200)
        out = run(L.lineage(population="EUR"))
        self.assertIsInstance(out, ErrorOut)
        self.assertEqual(out.error_type, "response_too_large")
        self.assertIn("over the", out.message)
        res = run(mcp.call_tool("lineage", {"population": "EUR"}))
        payload = res[1] if isinstance(res, tuple) else res
        payload = payload.get("result", payload) if isinstance(payload, dict) else payload
        self.assertTrue(payload["error"])
        self.assertEqual(payload["error_type"], "response_too_large")

    # SQL on `variants` that no `lineage()` call may issue (D28). Four rules, each one a
    # shape a statement that cost seconds had: no GROUP BY (the aggregate's own shape);
    # every statement restricted by chrom, pos or rsid, or bounded by LIMIT; any SUM over
    # rows - which has to read a column no index covers - bounded by LIMIT; and no
    # unbounded `count(*)` (D30's staleness check). An indexed count on one contig stays
    # allowed, and so does `max(rowid)`, which reads one b-tree entry, not the table.
    NO_GROUP_BY = re.compile(r"\bgroup\s+by\b")
    NO_FULL_COUNT = re.compile(r"\bcount\s*\(\s*\*\s*\)\s+from\s+variants\b(?!.*\bwhere\b)")
    O1_SHAPES = (re.compile(r"\bmax\s*\(\s*rowid\s*\)"),)

    def _trace_a_call(self):
        """Every SQL statement one whole `lineage()` call issues, from the genome
        connection the tool opens itself."""
        seen = []
        real = config.connect_ro

        def traced(which, *a, **kw):
            c = real(which, *a, **kw)
            c.set_trace_callback(seen.append)
            return c
        with mock.patch.object(config, "connect_ro", traced):
            out = run(L.lineage())
        self.assertNotIsInstance(out, ErrorOut)
        self.assertTrue(seen)
        return [" ".join(s.split()).lower() for s in seen
                if "from variants" in " ".join(s.split()).lower()]

    def _assert_bounded(self, hits):
        self.assertTrue(hits)
        for one in hits:
            if self.NO_GROUP_BY.search(one):
                self.fail(f"grouped scan of variants: {one[:160]}")
            if self.NO_FULL_COUNT.search(one):
                self.fail(f"unbounded count over variants: {one[:160]}")
            if any(p.search(one) for p in self.O1_SHAPES):
                continue
            self.assertTrue(" limit " in one or "chrom" in one or "rsid" in one
                            or " pos " in one, one[:160])
            if "sum(" in one:
                self.assertIn(" limit ", one, f"unbounded SUM over variants: {one[:160]}")

    def test_no_statement_in_a_call_aggregates_the_whole_variants_table(self):
        """Why: D28 - a single full-table aggregate (`variant_stats`, for the chrX/chrY
        signal) was 14.6 s of a 17.4 s call on the real genome, and nothing in the result
        said so: the cost is invisible until someone profiles it. This traces every SQL
        statement a whole call issues and fails if any of them scans the table to the end,
        so the cheap path cannot be undone by a later change somewhere else on it."""
        self.genome(PaternalTests.MALE + _filler() + PaternalTests.SEX_ROWS)
        self._assert_bounded(self._trace_a_call())

    def test_the_precomputed_path_is_traced_too(self):
        """Why: D30 - the guard above only ever saw a genome with nothing precomputed, so the
        path taken once `genome_summary` has stored its statistics - the path the deployment
        backfill will create - was untraced, which is exactly where a full-table count sat
        unnoticed. Same rules, on a genome that carries real stored statistics."""
        self.genome(PaternalTests.MALE + _filler() + PaternalTests.SEX_ROWS)
        PaternalTests._store_stats(self, os.environ["GENOME_DB"])
        hits = self._trace_a_call()
        self._assert_bounded(hits)
        self.assertTrue([h for h in hits if "max(rowid)" in h],   # the bounded check ran
                        "the stored statistics were not validated on this path")

    def test_the_whole_genome_flag_is_computed_once_for_all_sections(self):
        """Why: D28 - the flag is read by the maternal, paternal and archaic sections; it
        must be decided once per call and shared, not re-derived per section, however cheap
        each derivation has become."""
        self.genome(PaternalTests.MALE + _filler() + PaternalTests.SEX_ROWS)
        with mock.patch.object(genome_context, "looks_like_wgs",
                               wraps=genome_context.looks_like_wgs) as probe:
            out = self.tool()
        probe.assert_called_once()
        self.assertTrue(out.maternal.available or out.maternal.reason)

    def test_registered_with_a_short_honest_description(self):
        """Why: models pick tools from the description; it must open with when to use it,
        stay within the budget and name only real calls."""
        tools_ = {t.name: t for t in run(mcp.list_tools())}
        self.assertIn("lineage", tools_)
        d = " ".join(tools_["lineage"].description.split())
        self.assertTrue(d.startswith("Use when"))
        self.assertLessEqual(len(d), 2000)
        for m in re.finditer(r"\b([a-z][a-z_]*)\(([^()]*)\)", d):
            self.assertIn(m.group(1), tools_, m.group(0))
        for word in ("percentage", "one line of descent", "sub-branches", "available"):
            self.assertIn(word, d)

    def test_end_to_end_synthetic_genome(self):
        """Why: all four sections together on one genome, with the shipped mtDNA tree, a
        miniature Y bundle and a temp panel; the result stays under the size limit."""
        t = _mt()
        L._Y_PATH = self.write("y.json", _y_bundle())
        L._ARCHAIC_PATH = self.write("panel.json", _panel([_item()]))
        mt_rows = [("chrM", r["pos"], r["ref"], r["alt"], r["gt"])
                   for r in _rows_from_tokens(_expected(t, "H1"), t.rcrs)]
        rows = mt_rows + PaternalTests.MALE + _filler() + [("3", 1000, "T", "C", "0/1")]
        self.genome(rows)
        out = run(L.lineage(population="EUR"))
        self.assertIsInstance(out, L.LineageOut)
        self.assertEqual(out.maternal.haplogroup, "H1")
        self.assertEqual(out.paternal.label, "B1a or one of its sub-branches")
        self.assertEqual(out.archaic.items[0].copies, 1)
        self.assertFalse(out.finer_ancestry.available)
        self.assertLessEqual(len(out.model_dump_json()), config.max_response_chars())


if __name__ == "__main__":
    unittest.main()
