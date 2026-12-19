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
BLOCKED = ("mcp", "fastapi", "mcp_server.app", "mcp_server.server", "mcp_server.tools", "webapp")
OFFLINE = ("build_callable_regions", "build_prs_models", "build_prs_performance", "estimate_callable_regions", "prs_catalog_build",
           "build_pgx_data", "mcp_server.pgx_bundle",
           "build_finer_ancestry", "finer_ancestry_study",
           "build_lineage_data", "mcp_server.lineage_placement",
           "pmid_metadata", "prepare_catalogs", "rsid_to_pmid",
           "build_snpedia_db", "ncbi_eutils", "pmc_fulltext",
           "build_pubtypes", "build_search_index", "build_snpedia",
           "build_ld_blocks", "build_litvar", "build_mesh", "build_pop_freq",
           "build_allele_freq", "build_gene_lookup", "build_gwas",
           "build_clinvar",
           "build_prs_distributions", "build_prs_precomputed", "mcp_server.prs_refresh",
           "build_genome_summary", "mcp_server.config", "mcp_server.coverage",
           "mcp_server.call_quality", "mcp_server.loci", "mcp_server.errors",
           "mcp_server.prs_lock", "mcp_server.sqlite_checks",
           "mcp_server.genotypes", "mcp_server.scoring", "mcp_server.prs_store",
           "mcp_server.finer_ancestry", "mcp_server.frequencies", "mcp_server.schemas",
           "mcp_server.variant_identity", "mcp_server.variant_stats",
           "mcp_server.page_sources", "mcp_server.pagination",
           "mcp_server.tool_guard", "mcp_server.usage",
           "mcp_server.coordinates", "mcp_server.genotype_calls", "mcp_server.retrieval",
           "mcp_server.ancestry_inference", "mcp_server.availability", "mcp_server.genome_context",
           "mcp_server.summary_checks", "mcp_server.trait_panel", "mcp_server.trait_rules",
           "mcp_server.rarity", "mcp_server.variant_lookup", "mcp_server.findings",
           "mcp_server.finding_evidence", "mcp_server.discovery_ranking",
           "mcp_server.literature", "mcp_server.ancestry", "mcp_server.polygenic_scores",
           "mcp_server.genome_summary", "mcp_server.discovery")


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
            if module.precompute_fresh(genome, catalog):
                raise AssertionError("an unstamped precompute should be stale")
            builder = importlib.import_module("build_prs_precomputed")
            g.execute("DROP TABLE prs_precomputed")
            g.execute(builder.SCHEMA)
            g.execute(builder.META_SCHEMA)
            g.execute("INSERT INTO prs_precompute_meta VALUES ('r',?,NULL,NULL,0)",
                      (builder.precompute_sig(catalog),))
            g.commit()
            if not module.precompute_fresh(genome, catalog):
                raise AssertionError("completed empty catalog should be fresh")
            p.execute("INSERT INTO prs_scores VALUES ('PGS001')")
            p.commit()
            if module.precompute_fresh(genome, catalog):
                raise AssertionError("missing score should be stale")


def probe(name):
    if loaded := [mod for mod in sys.modules if blocked(mod)]:
        raise AssertionError(f"unexpected preloaded modules: {loaded}")
    sys.meta_path.insert(0, RejectServer())
    module = importlib.import_module(name)
    if name == "mcp_server.prs_refresh":
        exercise_refresh(module)


class ImportBoundaryTests(unittest.TestCase):
    def test_stdio_registration_does_not_require_refresh_lock(self):
        """Only stale scores need the refresh worker and its POSIX file lock."""
        probe = """
import sys
sys.modules["fcntl"] = None
import mcp_server.server
assert "mcp_server.prs_refresh" not in sys.modules
"""
        result = subprocess.run(
            [sys.executable, "-c", probe], cwd=ROOT, capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_import_forms(self):
        source = """
import mcp.types as types, mcp_server.config
from mcp_server import app as registration
def deferred():
    from . import server, coverage
    from .tools import polygenic_scores as score
    import webapp
"""
        self.assertCountEqual(filter(blocked, imports(source, "mcp_server")),
                              ["mcp.types", "mcp_server.app", "mcp_server.server",
                               "mcp_server.tools.polygenic_scores", "webapp"])

    def test_direct_and_deferred_imports(self):
        for name in OFFLINE:
            with self.subTest(module=name):
                path = ROOT.joinpath(*name.split(".")).with_suffix(".py")
                source_imports = imports(path.read_text(), name.rpartition(".")[0])
                self.assertEqual(list(filter(blocked, source_imports)), [])

    def test_tools_only_register_and_delegate(self):
        tree = ast.parse((ROOT / "mcp_server" / "tools.py").read_text())
        self.assertIsNotNone(ast.get_docstring(tree))
        adapters = []
        for node in tree.body[1:]:
            if isinstance(node, (ast.Import, ast.ImportFrom)):
                continue
            self.assertIsInstance(node, ast.AsyncFunctionDef)
            adapters.append(node.name)
            with self.subTest(tool=node.name):
                self.assertEqual([ast.unparse(d) for d in node.decorator_list],
                                 ["mcp.tool()", "tool_guard"])
                self.assertIsNotNone(ast.get_docstring(node))
                self.assertEqual(len(node.body), 2)
                result = node.body[1]
                self.assertIsInstance(result, ast.Return)
                self.assertIsInstance(result.value, ast.Await)
                call = result.value.value
                self.assertIsInstance(call, ast.Call)
                self.assertIsInstance(call.func, ast.Attribute)
                self.assertEqual(call.func.attr, node.name)
                self.assertEqual([ast.unparse(arg) for arg in call.args],
                                 [arg.arg for arg in node.args.args])
                self.assertEqual(call.keywords, [])
        self.assertEqual(adapters, ["query_variant", "query_findings", "infer_ancestry",
                                    "search_literature", "polygenic_scores", "genome_summary",
                                    "discover"])

    def test_feature_imports_avoid_adapter_helpers(self):
        # Only the server registers tools. Resources invoke the public handlers to
        # preserve validation, request isolation, response limits and usage events.
        allowed = {
            "semantic_retrieval_eval": {"mcp_server.tools.search_literature"},
            "server": {"mcp_server.tools"},
            "resources": {"mcp_server.tools.query_variant", "mcp_server.tools.query_findings",
                          "mcp_server.tools.search_literature"},
        }
        paths = list((ROOT / "mcp_server").glob("*.py"))
        paths.append(ROOT / "evals" / "semantic_retrieval_eval.py")
        for path in paths:
            with self.subTest(module=path.stem):
                refs = {ref for ref in imports(path.read_text(), path.parent.name)
                        if ref == "mcp_server.tools" or ref.startswith("mcp_server.tools.")}
                self.assertEqual(refs, allowed.get(path.stem, set()))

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
