"""Protect offline entry points from direct, deferred and transitive server imports."""

import ast
from contextlib import closing
import importlib
from importlib.util import resolve_name
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
BLOCKED = ("mcp", "mcp_server.app", "mcp_server.server", "mcp_server.tools", "webapp")
OFFLINE = ("build_prs_distributions", "build_prs_precomputed", "mcp_server.prs_refresh",
           "build_genome_summary", "mcp_server.config", "mcp_server.coverage",
           "mcp_server.call_quality", "mcp_server.loci", "mcp_server.errors",
           "mcp_server.prs_lock", "mcp_server.sqlite_checks")

# Delete each entry with its migration (A1 PRS, A2 summary). This also enables
# the runtime block for that consumer without changing its test ID.
LEGACY_TOOLS = {
    "build_prs_distributions": ("_effect_dosage", "_gt_alleles", "_prs_freq_expr",
                                "_split_dosage", "_PRS_SCORING_VERSION"),
    "build_prs_precomputed": ("_norm_chrom", "_score_models", "_build_callable_lookup",
                              "_prs_precompute_sig", "_prs_freq_expr"),
    "mcp_server.prs_refresh": ("_PRS_PRECOMPUTED_SQL", "_prs_precompute_sig"),
    "build_genome_summary": ("_variant_stats",),
}


def blocked(name):
    return any(name == prefix or name.startswith(prefix + ".") for prefix in BLOCKED)


def imports(source, package):
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name
        elif isinstance(node, ast.ImportFrom):
            parent = resolve_name("." * node.level + (node.module or ""), package)
            for alias in node.names:
                yield f"{parent}.{alias.name}"


class RejectServer:
    def find_spec(self, fullname, path, target=None):
        if blocked(fullname):
            raise AssertionError(f"server import from offline code: {fullname}")


def exercise_refresh(module):
    with tempfile.TemporaryDirectory() as tmp:
        genome = str(Path(tmp) / "genome.db")
        catalog = str(Path(tmp) / "prs.db")
        with closing(sqlite3.connect(genome)) as g, closing(sqlite3.connect(catalog)) as p:
            g.execute("CREATE TABLE prs_precomputed(score_id, raw_score, variants_used, "
                      "variants_mapped, palindromic, ref_frac, abs_sum, catalog_sig)")
            p.execute("CREATE TABLE prs_scores(score_id)")
            if not module.precompute_fresh(genome, catalog):
                raise AssertionError("empty catalog should be fresh")
            p.execute("INSERT INTO prs_scores VALUES ('PGS001')")
            p.commit()
            if module.precompute_fresh(genome, catalog):
                raise AssertionError("missing score should be stale")


def probe(name):
    if name not in LEGACY_TOOLS:
        if loaded := [mod for mod in sys.modules if blocked(mod)]:
            raise AssertionError(f"unexpected preloaded modules: {loaded}")
        sys.meta_path.insert(0, RejectServer())
    module = importlib.import_module(name)
    if name == "mcp_server.prs_refresh":
        exercise_refresh(module)


class ImportBoundaryTests(unittest.TestCase):
    def test_import_forms(self):
        source = """
import mcp.types as types, mcp_server.config
from mcp_server import app as registration
def deferred():
    from . import server, coverage
    from .tools import _score_models as score
    import webapp
"""
        self.assertCountEqual(filter(blocked, imports(source, "mcp_server")),
                              ["mcp.types", "mcp_server.app", "mcp_server.server",
                               "mcp_server.tools._score_models", "webapp"])

    def test_direct_and_deferred_imports(self):
        for name in OFFLINE:
            with self.subTest(module=name):
                path = ROOT.joinpath(*name.split(".")).with_suffix(".py")
                source_imports = imports(path.read_text(), name.rpartition(".")[0])
                expected = ["mcp_server.tools." + fn for fn in LEGACY_TOOLS.get(name, ())]
                self.assertCountEqual(filter(blocked, source_imports), expected)

    def test_fresh_process_imports_and_refresh(self):
        for name in OFFLINE:
            with self.subTest(module=name):
                result = subprocess.run(
                    [sys.executable, "-m", "tests.test_import_boundaries", name],
                    cwd=ROOT, capture_output=True, text=True, timeout=60,
                )
                self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    probe(sys.argv[1])
