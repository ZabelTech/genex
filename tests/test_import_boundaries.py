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
# These root modules serve, orchestrate or export web uploads.
SERVICE_ENTRY_POINTS = {"sqlite_export", "upload_jobs", "webapp"}
OFFLINE_BUILDERS = tuple(sorted(
    path.stem for path in ROOT.glob("*.py")
    if path.is_file() and path.stem not in SERVICE_ENTRY_POINTS
))
OFFLINE_SERVER_MODULES = (
    "mcp_server.admission",
    "mcp_server.ancestry",
    "mcp_server.ancestry_inference",
    "mcp_server.availability",
    "mcp_server.call_quality",
    "mcp_server.config",
    "mcp_server.coordinates",
    "mcp_server.coverage",
    "mcp_server.discovery",
    "mcp_server.discovery_ranking",
    "mcp_server.errors",
    "mcp_server.finding_evidence",
    "mcp_server.findings",
    "mcp_server.finer_ancestry",
    "mcp_server.frequencies",
    "mcp_server.genome_context",
    "mcp_server.genome_summary",
    "mcp_server.genotype_calls",
    "mcp_server.genotypes",
    "mcp_server.lineage_placement",
    "mcp_server.literature",
    "mcp_server.loci",
    "mcp_server.page_sources",
    "mcp_server.pagination",
    "mcp_server.pgx_bundle",
    "mcp_server.pgx_evidence",
    "mcp_server.polygenic_scores",
    "mcp_server.prs_lock",
    "mcp_server.prs_refresh",
    "mcp_server.prs_store",
    "mcp_server.rarity",
    "mcp_server.retrieval",
    "mcp_server.schemas",
    "mcp_server.score_stability",
    "mcp_server.scoring",
    "mcp_server.sqlite_checks",
    "mcp_server.summary_checks",
    "mcp_server.tool_guard",
    "mcp_server.trait_panel",
    "mcp_server.trait_rules",
    "mcp_server.usage",
    "mcp_server.variant_identity",
    "mcp_server.variant_lookup",
    "mcp_server.variant_stats",
)
OFFLINE = OFFLINE_BUILDERS + OFFLINE_SERVER_MODULES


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
                registration, guard = node.decorator_list
                self.assertEqual(ast.unparse(guard), "tool_guard")
                self.assertIsInstance(registration, ast.Call)
                self.assertEqual(ast.unparse(registration.func), "mcp.tool")
                self.assertEqual(registration.args, [])
                if node.name in ("polygenic_scores", "discover"):
                    # Permit one support threshold in the text, never logic or calls.
                    description, = registration.keywords
                    self.assertEqual(description.arg, "description")
                    self.assertIsInstance(description.value, ast.JoinedStr)
                    before, threshold, after = description.value.values
                    self.assertIsInstance(before, ast.Constant)
                    self.assertIsInstance(after, ast.Constant)
                    self.assertIsInstance(threshold, ast.FormattedValue)
                    self.assertEqual(ast.unparse(threshold.value), "MIN_SUPPORTED_PERCENT")
                    self.assertEqual(threshold.conversion, -1)
                    self.assertIsNone(threshold.format_spec)
                else:
                    self.assertEqual(registration.keywords, [])
                self.assertIsNotNone(ast.get_docstring(node))
                self.assertEqual(len(node.body), 2)
                result = node.body[1]
                self.assertIsInstance(result, ast.Return)
                self.assertIsInstance(result.value, ast.Await)
                call = result.value.value
                self.assertIsInstance(call, ast.Call)
                self.assertIsInstance(call.func, ast.Attribute)
                self.assertIsInstance(call.func.value, ast.Name)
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
