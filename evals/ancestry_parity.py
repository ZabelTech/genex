"""Re-run the held-out and dropout study on a prepared Phase 3 extraction.

    python -m evals.ancestry_parity --work DIR --sample-panel FILE \
        --baseline REVIEWED_RESULTS.json --db CANDIDATE_PANEL.db

All inputs are read-only. The baseline must be a reviewed `measure` result
with shipped_rule and clustered_dropout, not the historical prototype.
"""
from __future__ import annotations

import argparse
import json
import re
import tempfile
from pathlib import Path
from unittest.mock import patch

import numpy as np

import build_finer_ancestry as builder
import finer_ancestry_study as study
from mcp_server import finer_ancestry as runtime

COUNTS = ("n", "n_placed", "n_correct_placed", "n_flagged", "n_not_placed",
          "n_flagged_reported")
SCHEMES = {"contiguous_blocks", "whole_chromosomes", "random"}
FRACTIONS = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]


def check(name, actual, expected):
    if actual != expected:
        raise ValueError(f"{name}: expected {expected!r}, got {actual!r}")


def pct(value):
    """Publication precision used by the measured figures and the runtime."""
    return f"{100 * value:.1f}%"


def held_out(row):
    counts = tuple(row[k] for k in COUNTS)
    n, placed, correct, flagged, unplaced, reported = counts
    if not (0 <= correct <= placed <= n and 0 <= reported <= placed and placed
            and min(counts) >= 0 and placed + flagged + unplaced == n):
        raise ValueError(f"invalid or empty held-out counts {counts}")
    rate, accuracy = pct(placed / n), pct(row["top1_placed"])
    check("placed accuracy", accuracy, pct(correct / placed))
    lo, hi = row["ci_placed"]
    return counts, [rate, accuracy, pct(lo), pct(hi), pct(flagged / n), pct(unplaced / n)]


def dropout(block, repetitions):
    """Check all 18 cells, including the number of draws that produced answers."""
    check("dropout repetitions", block["repetitions"], repetitions)
    check("dropout fractions", block["fractions"], FRACTIONS)
    check("dropout schemes", set(block["schemes"]), SCHEMES)
    figures = {}
    for scheme, cells in block["schemes"].items():
        check(scheme, [c["fraction"] for c in cells], FRACTIONS)
        for cell in cells:
            check(f"{scheme} draws", cell["n_repetitions"], repetitions)
            figures[scheme, cell["fraction"]] = tuple(
                pct(cell[key]) for key in ("realised_fraction", "placed_fraction",
                                           "top1_placed", "delta_top1_placed"))
    return figures


def displayed(panel, gid, row, total):
    """Give each group an unambiguous placement and inspect the actual D37 response."""
    scored = {"group_posteriors": {g: float(g == gid) for g in panel["group_ids"]},
              "mixture_margin_per_marker": panel["admix_margin_threshold"],
              "between_or_outside_reference_groups": False,
              "closest_two_population_mixture": panel["populations"][:2],
              "group_confidence": 1.0, "nearest_populations": []}
    n = len(panel["markers"])
    out = runtime.decide(scored, panel, counts=(n, n, 0), has_track=True)
    check(f"{gid} placement", (out["available"], out["status"], out["group"]),
          (True, "placed", gid))
    counts, percentages = held_out(row)
    check(f"{gid} panel counts", tuple(panel["group_accuracy"][gid][k] for k in COUNTS),
          counts)
    acc = out["accuracy"]
    check(f"{gid} denominators", (acc.n_group, acc.n_reference_samples), (row["n"], total))
    check(f"{gid} accuracy", [pct(acc.group_top1_placed), *map(pct, acc.group_ci)],
          percentages[1:4])
    check(f"{gid} fractions",
          [acc.group_placed_fraction, acc.group_flagged_fraction, acc.group_not_placed_fraction],
          [round(row[k] / row["n"], 4) for k in ("n_placed", "n_flagged", "n_not_placed")])
    check(f"{gid} displayed figures", re.findall(r"\d+\.\d%", out["accuracy_note"]), percentages)
    note = out["accuracy_note"]
    if str(row["n"]) not in note or str(total) not in note:
        raise ValueError(f"{gid}: missing denominators")
    if note not in out["statements"]:
        raise ValueError(f"{gid}: missing accuracy statement")


def compare(expected, measured, panel, *, repetitions=20):
    baseline, current = expected["shipped_rule"], measured["shipped_rule"]
    groups = set(panel["group_ids"])
    if not groups:
        raise ValueError("empty group comparison")
    check("baseline groups", set(baseline["per_group"]), groups)
    check("measured groups", set(current["per_group"]), groups)
    overall = current["overall"]
    check("overall", held_out(overall), held_out(baseline["overall"]))
    rows = current["per_group"]
    for field in COUNTS:
        check("overall " + field, sum(row[field] for row in rows.values()), overall[field])
    for gid in sorted(groups):
        row = rows[gid]
        check(gid, held_out(row), held_out(baseline["per_group"][gid]))
        displayed(panel, gid, row, overall["n"])
    required = dropout(expected["clustered_dropout"], repetitions)
    for label, src in (("study", measured), ("panel", panel["meta"])):
        block = src["clustered_dropout"]
        check(f"{label} baseline", pct(block["baseline_top1_placed"]), pct(overall["top1_placed"]))
        for key, figures in dropout(block, repetitions).items():
            check(f"{label} dropout {key}", figures, required[key])
    for gid, row in sorted(rows.items()):
        print(f"{gid} n={row['n']} matches={row['n_correct_placed']} "
              f"mismatches={row['n_placed'] - row['n_correct_placed']} "
              f"abstentions={row['n'] - row['n_placed']}")
    print(f"dropout matches={len(required)}/{len(required)} repetitions={repetitions}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("work", "sample-panel", "baseline", "db"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args(argv)
    expected = json.loads(args.baseline.read_text())
    panel = runtime.load_panel(str(args.db))
    chroms = [str(c) for c in range(1, 23)]
    done = builder.extracted_chromosomes(args.work)
    check("autosomes", sorted(done, key=int), chroms)
    check("LD exclusions", builder.ld_setting_from_done(done)[0], panel["meta"]["ld_regions_excluded"])
    for chrom in chroms:
        params = builder.extract_params(done[chrom]["params"]["ld_regions_sha256"])
        if not builder.done_is_reusable(args.work, chrom, params):
            raise ValueError(f"missing or changed extraction on chromosome {chrom}")
    check("panel groups", set(panel["group_ids"]), set(runtime.GROUP_LABELS))
    check("panel chromosomes", panel["meta"]["chroms"], ",".join(chroms))
    check("panel sample counts", panel["n_samples"], expected["meta"]["pop_counts"])
    check("Phase 3 sample count", sum(panel["n_samples"].values()), 2504)
    check("baseline seeds and folds", (study.SEED, study.NFOLD), (20130502, 5))
    check("group threshold", panel["group_threshold"], runtime.GROUP_THRESHOLD)
    check("baseline release", panel["meta"]["release"], builder.RELEASE)
    samples = (args.work / "samples.txt").read_text().splitlines()
    check("unique samples", (len(samples), len(set(samples))), (2504, 2504))
    if set(samples) != set(study.read_sample_panel(args.sample_panel)):
        raise ValueError("Phase 3 sample membership changed")
    # Reject the five-chromosome prototype or incomplete baseline before the expensive run.
    check("baseline groups", set(expected["shipped_rule"]["per_group"]), set(panel["group_ids"]))
    dropout(expected["clustered_dropout"], repetitions=20)
    shipped = json.loads(Path(builder.shipped_panel_path(args.work)).read_text())
    if panel["markers"] != shipped["markers"] or panel["populations"] != shipped["populations"]:
        raise ValueError("candidate panel does not match the extracted build")
    print(f"seed={study.SEED} baseline_sha256={builder.sha256_file(args.baseline)} "
          f"panel_sha256={builder.sha256_file(args.db)}")
    with tempfile.TemporaryDirectory() as tmp, patch.object(
            study, "RNG", np.random.default_rng(study.SEED)):
        path = Path(tmp) / "results.json"
        study.main(work=args.work, out=path, chroms=chroms, markers=len(panel["markers"]),
                   sample_panel=args.sample_panel)
        measured = json.loads(path.read_text())
    for name in ("chroms", "main_n", "nfold", "fold_sizes", "pop_counts", "n_samples",
                 "pops", "sup_of_pop", "group_threshold",
                 "n_pool_markers", "n_maf_pass", "n_after_prune"):
        check(name, measured["meta"][name], expected["meta"][name])
    check("sample denominator", measured["shipped_rule"]["overall"]["n"], 2504)
    compare(expected, measured, panel)


if __name__ == "__main__":
    main()
