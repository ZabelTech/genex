"""Genoscope mutation check v1. Run with python -m tests.check_mutations.

One first-order mutant per comparison or score multiplication. Compile the
target function in memory. Swapping its code also exercises imported aliases.
Only a test assertion on an exercised path counts as detection.
"""
from __future__ import annotations

import ast
import copy
import csv
import inspect
import json
import os
import sys
import textwrap
import unittest
from collections import Counter
from pathlib import Path
from unittest.mock import patch

from mcp_server import (call_quality, clinical, coverage, genotypes, pgx, pgx_evidence,
                        score_stability, scoring)
from tests import test_check_candidate as boundaries
from tests import test_decisions as cases


VERSION = 1
PRS_TARGETS = {
    scoring.effect_dosage: cases.DosageTests,
    scoring.split_dosage: cases.SplitTests,
    genotypes.resolved_pair: cases.SplitTests,
    scoring.site_evidence: cases.ScoreTests,
    scoring._uncalled: cases.ScoreTests,
    scoring._fallback: cases.ScoreTests,
    scoring.score_evidence: cases.ScoreTests,
    scoring.consistent_counts: cases.ScoreTests,
    scoring.rank_eligibility: cases.ScoreTests,
    score_stability.tie_tolerance: cases.PercentileTests,
    scoring.window_rank: cases.PercentileTests,
    score_stability.rank_class: boundaries.SelectionChecks,
    score_stability.exclusion: boundaries.SelectionChecks,
}
TARGETS = {
    call_quality._quality: cases.QualityTests,
    call_quality.independent_references: cases.QualityTests,
    call_quality.clear_winner: cases.QualityTests,
    clinical._resolve_genotype: cases.ClinicalTests,
    pgx.resolve_site: cases.SiteTests,
    coverage.absent_site: cases.SiteTests,
    pgx._matching_call: cases.SiteTests,
    pgx._resolve_dosages: cases.SiteTests,
    pgx_evidence.SiteCounts.discovery_support: boundaries.SelectionChecks,
    **PRS_TARGETS,
}
REPLACE = {ast.Eq: ast.NotEq, ast.NotEq: ast.Eq, ast.In: ast.NotIn, ast.NotIn: ast.In,
           ast.Lt: ast.LtE, ast.LtE: ast.Lt, ast.Gt: ast.GtE, ast.GtE: ast.Gt}
# Keyed by behavior so a change elsewhere cannot silently inherit an exception.
EQUIVALENT = {
    ("mcp_server.clinical._resolve_genotype", "len(calls) > 1 -> len(calls) >= 1"):
        "For one joined row, min by the concordance key returns that same row.",
    ("mcp_server.pgx.resolve_site", "len(rows) > 1 -> len(rows) >= 1"):
        "A single placeholder cannot supply a recognized indel to populate paired_refs.",
    ("mcp_server.pgx.resolve_site", "A in _PLACEHOLDER_ALTS -> A not in _PLACEHOLDER_ALTS"):
        "Only a mixture can populate and use paired_refs. Either condition is true for a mixture.",
}


def mutations(fn):
    tree = ast.parse(textwrap.dedent(inspect.getsource(fn)))
    ast.increment_lineno(tree, fn.__code__.co_firstlineno - 1)
    for node in ast.walk(tree):
        if isinstance(node, ast.Compare) and len(node.ops) == 1 and type(node.ops[0]) in REPLACE:
            replacement = ast.Compare(node.left, [REPLACE[type(node.ops[0])]()], node.comparators)
        elif (fn in PRS_TARGETS and isinstance(node, ast.BinOp)
              and isinstance(node.op, ast.Mult)):
            replacement = ast.BinOp(node.left, ast.Add(), node.right)
        else:
            continue
        yield tree, node, replacement


def inventory():
    """Track logical targets across module moves and promotion to public names."""
    for fn in TARGETS:
        for _, old, new in mutations(fn):
            op = old.ops[0] if isinstance(old, ast.Compare) else old.op
            replacement = new.ops[0] if isinstance(new, ast.Compare) else new.op
            yield (fn.__name__.lstrip("_"), type(op).__name__, type(replacement).__name__,
                   ast.unparse(old), ast.unparse(new))


def check_inventory():
    # Track each occurrence, including comparisons moved to shared decisions.
    with Path(__file__).with_name("data").joinpath("interface/mutations.tsv").open() as f:
        rows = csv.reader(f, delimiter="\t")
        next(rows)
        expected = Counter(map(tuple, rows))
    actual = Counter(inventory())
    if expected != actual:
        raise SystemExit(f"Mutation inventory changed: missing={expected - actual}, "
                         f"added={actual - expected}")


def run_cases(cls):
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(cls)
    result = unittest.TestResult()
    suite.run(result)
    if not result.testsRun or result.skipped or result.expectedFailures or result.unexpectedSuccesses:
        raise RuntimeError(f"Incomplete controls for {cls.__name__}")
    return result


def trial(fn, cls, tree, old, new):
    # Replacing just the selected node records reachability even for short-circuit
    # decisions and generator expressions whose enclosing statement is covered.
    class Replace(ast.NodeTransformer):
        def visit(self, node):
            if node is old:
                return ast.copy_location(ast.Call(ast.Name("_mutated_value", ast.Load()), [new], []), old)
            return super().visit(node)

    reached = False

    def observe(value):
        nonlocal reached
        reached = True
        return value

    # Copy the function tree together with the node references to isolate each edit.
    tree, old, new = copy.deepcopy((tree, old, new))
    source = ast.fix_missing_locations(Replace().visit(tree))
    namespace = {}
    exec(compile(source, "<mutation>", "exec"), fn.__globals__, namespace)
    original = fn.__code__
    try:
        fn.__code__ = namespace[fn.__name__].__code__
        with patch.dict(fn.__globals__, _mutated_value=observe):
            result = run_cases(cls)
    finally:
        fn.__code__ = original
    if result.errors:
        return "invalid", result.errors[0][1]
    if not reached:
        return "untested", ""
    if result.failures:
        return "detected", result.failures[0][0].id()
    return "surviving", ""


def main():
    if sys.implementation.name != 'cpython' or sys.version_info[:2] != (3, 12):
        raise SystemExit("The mutation tool is pinned to CPython 3.12")
    print(f"Genoscope mutation check v{VERSION}, Python {sys.version.split()[0]}")
    check_inventory()
    failed = False
    justified = set()
    for fn, cls in TARGETS.items():
        name = f"{fn.__module__}.{fn.__qualname__}"
        clean = run_cases(cls)
        if not clean.wasSuccessful():
            raise SystemExit(f"Broken controls for {name}: {clean.errors or clean.failures}")
        counts = Counter()
        for tree, old, new in mutations(fn):
            change = f"{ast.unparse(old)} -> {ast.unparse(new)}"
            # The new ratio guard needs an explicit assertion about log(0).
            # A math-domain exception in the general score suite is an invalid trial.
            controls = cls
            if fn is scoring.score_evidence and ast.unparse(old) == "w <= 0":
                controls = boundaries.RatioChecks
                clean = run_cases(controls)
                if not clean.wasSuccessful():
                    raise SystemExit(f"Broken ratio controls: {clean.errors or clean.failures}")
            status, detail = trial(fn, controls, tree, old, new)
            counts[status] += 1
            if (status == 'surviving' and (name, change) in EQUIVALENT
                    and (name, change) not in justified):
                detail = EQUIVALENT[name, change]
                justified.add((name, change))
            elif status != "detected":
                failed = True
            print(f"{name}:{old.lineno} {change} [{status}] {detail}")
        if not counts or not counts["detected"]:
            failed = True
        report = {key: counts[key] for key in ("detected", "surviving", "untested", "invalid")}
        print(json.dumps(dict(target=name, generated=counts.total(), **report)))
    if set(EQUIVALENT) != justified:
        raise SystemExit("Review obsolete mutation exceptions")
    if failed:
        raise SystemExit("Unresolved mutations")


if __name__ == "__main__":
    os.environ["GENOSCOPE_USAGE_LOG"] = "off"
    main()
