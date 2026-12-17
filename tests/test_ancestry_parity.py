"""Small hand-counted controls for the offline ancestry study and D37 gate."""
from __future__ import annotations

import copy
import math
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import finer_ancestry_study as study
from evals import ancestry_parity as parity
from mcp_server import finer_ancestry as runtime
from tests.test_finer_ancestry import (
    FIXTURE_GROUP_IDS, FIXTURE_N_SAMPLES, build_fixture_db, fixture_results,
)


def reference(n, placed, correct, ci):
    return dict(n=n, n_placed=placed, n_correct_placed=correct, n_flagged=n - placed,
                n_not_placed=0, n_flagged_reported=0, top1_placed=correct / placed,
                ci_placed=ci)


def hand_counts():
    # Wilson 95% score intervals at one decimal percent (z = 1.96).
    rows = {g: reference(4, 4, 4, [0.510, 1]) for g in FIXTURE_GROUP_IDS}
    rows["FIN"] = reference(4, 3, 2, [0.208, 0.939])
    return {"per_group": rows, "overall": reference(24, 23, 22, [0.790, 0.992])}


def experiment():
    """Give each group one distinct bit per chromosome across ten chromosomes.

    Four held-out samples per group. One FIN row looks exactly like JPT,
    one has a FIN and a JPT haplotype. Redundant markers keep both exceptions
    visible across the entire dropout grid. No production calls set the answers.
    """
    gids = FIXTURE_GROUP_IDS
    bits = np.tile(np.eye(len(gids)), 10)
    calls = np.repeat(2 * bits, 4, axis=0)
    fin, jpt = gids.index("FIN"), gids.index("JPT")
    calls[4 * fin] = 2 * bits[jpt]
    calls[4 * fin + 1] = bits[fin] + bits[jpt]
    fold = dict(G=calls, f=bits * 0.98 + 0.01, truth=np.repeat(gids, 4).tolist(),
                chrom=np.repeat(np.arange(10), 6), pos=np.arange(60))
    args = dict(temper=1, admix_threshold=0.05, group_threshold=0.6,
                gmap=np.arange(6), group_ids=gids)

    expected = {"shipped_rule": hand_counts()}
    held, _ = study.dropout_cell("random", 0, 0, [fold], **args)
    measured = {"shipped_rule": held}
    for obj in (expected, measured):
        obj["clustered_dropout"] = dict(fractions=parity.FRACTIONS, repetitions=2,
                                        baseline_top1_placed=22 / 23, schemes={})
    for scheme in sorted(parity.SCHEMES):
        actual, target = [], []
        for frac in parity.FRACTIONS:
            # At 60 markers, a 5% step is three markers. A chromosome is six.
            removed = math.ceil(frac * 10) / 10 if scheme == "whole_chromosomes" else frac
            target.append(dict(fraction=frac, n_repetitions=2, realised_fraction=removed,
                               placed_fraction=23 / 24, top1_placed=22 / 23, delta_top1_placed=0))
            rates, accuracies, fractions = [], [], []
            for rep in range(2):
                result, realised = study.dropout_cell(scheme, frac, rep, [fold], **args)
                parity.check("dropout groups", set(result["per_group"]), set(gids))
                for gid, row in result["per_group"].items():
                    parity.check(f"{scheme} {frac} {gid}", parity.held_out(row),
                                 parity.held_out(expected["shipped_rule"]["per_group"][gid]))
                overall = result["overall"]
                rates.append(overall["n_placed"] / overall["n"])
                accuracies.append(overall["top1_placed"])
                fractions.append(realised)
            actual.append(dict(fraction=frac, n_repetitions=len(rates),
                               realised_fraction=np.mean(fractions), placed_fraction=np.mean(rates),
                               top1_placed=np.mean(accuracies),
                               delta_top1_placed=np.mean(accuracies) - held["overall"]["top1_placed"]))
        measured["clustered_dropout"]["schemes"][scheme] = actual
        expected["clustered_dropout"]["schemes"][scheme] = target
    return expected, measured


class AncestryParity(unittest.TestCase):
    def test_held_out_dropout_and_displayed_group_figures(self):
        expected, measured = experiment()
        # The panel writer takes group sizes from the population table.
        sizes = {pop: 4 // len(gid.split("+")) for gid in FIXTURE_GROUP_IDS
                 for pop in gid.split("+")}
        with tempfile.TemporaryDirectory() as tmp, patch.dict(FIXTURE_N_SAMPLES, sizes):
            results = fixture_results(**measured)
            path = build_fixture_db(str(Path(tmp) / "panel.db"), results=results)
            panel = runtime.load_panel(path)
            parity.compare(expected, measured, panel, repetitions=2)

            # A 2/3 group must stay visible (D37), quoting its own interval.
            wrong = copy.deepcopy(panel)
            wrong["group_accuracy"]["FIN"]["ci_placed_lo"] = 0.50
            with self.assertRaisesRegex(ValueError, "FIN accuracy"):
                parity.compare(expected, measured, wrong, repetitions=2)
            measured["clustered_dropout"]["schemes"]["random"].pop()
            with self.assertRaisesRegex(ValueError, "random"):
                parity.compare(expected, measured, panel, repetitions=2)
