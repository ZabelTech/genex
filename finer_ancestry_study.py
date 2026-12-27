#!/usr/bin/env python3
"""Finer-ancestry held-out study, run by `build_finer_ancestry.py measure`.

Promoted from `specs/finer-ancestry/study.py` (which stays byte-identical as the record of
what was measured for research.md) with the eight edits of the spec's stage 3 and nothing
else: parameters instead of command-line and environment reads, `meta.main_n` and the
resource measurements, the `shipped_rule` block, the reduced marker pool, the `extract`
file readers, the clustered-dropout experiment, one partition (`refined13`), and the
top-six `flagged_by_shipped_rule` re-measurement of the admixture simulation.

Everything here is held-out: marker selection, LD pruning, informativeness ranking and
allele-frequency estimation use training folds only. Outputs the `results.json` the builder
turns into the panel db; importing the module has no side effects (test 18).

The calling rule is not defined here: `classify` and `AMERICAS_GROUP` are imported from
`mcp_server.finer_ancestry`, so the accuracy measured below is the accuracy of the rule that
ships, and there is one definition of it.
"""
from __future__ import annotations

import json
import math
import resource
import time
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from os import PathLike
from typing import NotRequired, TypedDict

import numpy as np
from numpy.typing import NDArray

from mcp_server.finer_ancestry import (AMERICAS_GROUP, GROUP_THRESHOLD, MIX_TOPN,
                                       classify)

SEED = 20130502
RNG = np.random.default_rng(SEED)
NFOLD = 5
DEFAULT_MAIN_N = 5000
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
R2_MAX = 0.1          # LD pruning threshold
LD_WIN, LD_STEP = 100, 50
MAF_MIN = 0.05        # per-fold, on training samples
SMOOTH = 1.0          # Laplace pseudo-count on each allele
EPS = 1e-9
SHIP_PARTITION = "refined13"
# Clustered dropout (D16/D26): the measured grid of usable fractions is 0.95 ... 0.70.
DROPOUT_FRACTIONS = (0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
DROPOUT_REPS = 20
DROPOUT_SCHEMES = ("contiguous_blocks", "whole_chromosomes", "random")
KB_PER_MB = 1024

type Path = str | PathLike[str]
type IntArray = NDArray[np.integer]
type FloatArray = NDArray[np.floating]
type BoolArray = NDArray[np.bool_]
type Strings = NDArray[np.str_]
type Interval = tuple[float, float]


class HeldOutCounts(TypedDict):
    n: int
    n_placed: int
    n_flagged: int
    n_flagged_reported: int
    n_not_placed: int
    n_correct_placed: int


class HeldOutResult(HeldOutCounts):
    top1_placed: float | None
    ci_placed: list[float] | None


class ShippedRuleResult(TypedDict):
    per_group: dict[str, HeldOutResult]
    overall: HeldOutResult


class DropoutFold(TypedDict):
    G: FloatArray
    f: FloatArray
    chrom: IntArray
    pos: IntArray
    truth: list[str]


class DropoutCell(TypedDict):
    fraction: float
    realised_fraction: float
    top1_placed: float | None
    placed_fraction: float | None
    delta_top1_placed: float | None
    n_repetitions: int


class ClusteredDropout(TypedDict):
    fractions: list[float]
    repetitions: int
    baseline_top1_placed: float | None
    schemes: dict[str, list[DropoutCell]]


@dataclass(frozen=True)
class TrainedFold:
    pruned: BoolArray
    f: FloatArray
    n_maf: int
    n_pruned: int
    markers: dict[int, IntArray]


def log(*args: object) -> None:
    print(*args, flush=True)


def peak_rss_mb() -> float:
    """Measured peak resident set size of this process, so the next run replaces the
    spec's estimate with a number (spec stage 3 edit 2)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / KB_PER_MB


# ───────────────────────── data ─────────────────────────
def read_sample_panel(path: Path) -> dict[str, tuple[str, str]]:
    """`sample -> (population, superpopulation)` from the 1000 Genomes panel file the
    builder downloads and passes by path (spec stage 3 edit 5)."""
    panel = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and f[0]:
                panel[f[0]] = (f[1], f[2])
    if not panel:
        raise ValueError(f"sample panel {path} has no rows")
    return panel


def read_alleles(work: Path, chroms: Sequence[str | int]) -> dict[tuple[int, int], tuple[str, str]]:
    """`(chrom, pos) -> (ref, alt)` from the `extract` stage's `alleles.<c>.tsv` files.
    Only the first four columns are read: the stage writes four, and an older five-column
    file (chrom, pos, ref, alt, af) still works (spec stage 3 edit 5)."""
    alleles = {}
    for c in chroms:
        with open(f"{work}/alleles.{c}.tsv") as fh:
            for line in fh:
                if not line.strip():
                    continue
                ch, p, ref, alt = line.rstrip("\n").split("\t")[:4]
                alleles[(int(ch), int(p))] = (ref, alt)
    if not alleles:
        raise ValueError(f"no alleles were read from {work}")
    return alleles


def load(work: Path, chroms: Sequence[str | int], sample_panel: Path) -> tuple[
    IntArray, IntArray, IntArray, IntArray, Strings, Strings, Strings
]:
    h0 = np.concatenate([np.load(f"{work}/h0.{c}.npy") for c in chroms])
    h1 = np.concatenate([np.load(f"{work}/h1.{c}.npy") for c in chroms])
    pos = np.concatenate([np.load(f"{work}/pos.{c}.npy") for c in chroms])
    chrom = np.concatenate([np.full(len(np.load(f"{work}/pos.{c}.npy")), int(c))
                            for c in chroms])
    with open(f"{work}/samples.txt") as fh:
        samples = [l.strip() for l in fh if l.strip()]
    panel = read_sample_panel(sample_panel)
    pops = np.array([panel[s][0] for s in samples])
    sups = np.array([panel[s][1] for s in samples])
    return h0, h1, pos, chrom, np.array(samples), pops, sups


# ─────────────────── marker selection (train only) ───────────────────
def allele_freqs(dos_train: IntArray, pop_idx_train: IntArray, npop: int) -> tuple[FloatArray, FloatArray]:
    """ALT allele frequency per population, Laplace-smoothed. (npop, M)"""
    M = dos_train.shape[1]
    alt = np.zeros((npop, M))
    n = np.zeros(npop)
    for k in range(npop):
        sel = pop_idx_train == k
        n[k] = sel.sum()
        alt[k] = dos_train[sel].sum(axis=0)
    f = (alt + SMOOTH) / (2 * n[:, None] + 2 * SMOOTH)
    return f, n


def informativeness(f: FloatArray, weights: FloatArray | None = None) -> FloatArray:
    """Rosenberg et al. 2003 In (mutual information between allele and
    population, nats) for biallelic markers, with equal population weights
    unless given."""
    K = f.shape[0]
    w = np.full(K, 1.0 / K) if weights is None else weights / weights.sum()
    fb = w @ f

    def H(p: FloatArray) -> FloatArray:
        p = np.clip(p, EPS, 1 - EPS)
        return -(p * np.log(p) + (1 - p) * np.log1p(-p))
    return H(fb) - w @ H(f)


def ld_prune(dos: IntArray, chrom: IntArray, keep_mask: BoolArray,
             r2max: float = R2_MAX, win: int = LD_WIN, step: int = LD_STEP) -> BoolArray:
    """Greedy sliding-window r^2 pruning on training genotypes. Returns a
    boolean mask over all markers (False where dropped)."""
    keep = keep_mask.copy()
    idx_all = np.flatnonzero(keep_mask)
    for c in np.unique(chrom):
        idx = idx_all[chrom[idx_all] == c]
        g = dos[:, idx].astype(np.float32)
        g -= g.mean(axis=0)
        sd = g.std(axis=0)
        sd[sd == 0] = 1
        g /= sd
        alive = np.ones(len(idx), dtype=bool)
        nsamp = g.shape[0]
        for start in range(0, max(1, len(idx) - 1), step):
            sl = slice(start, min(start + win, len(idx)))
            loc = np.flatnonzero(alive[sl]) + start
            if len(loc) < 2:
                continue
            sub = g[:, loc]
            r = (sub.T @ sub) / nsamp
            r2 = r * r
            np.fill_diagonal(r2, 0.0)
            for a in range(len(loc)):
                if not alive[loc[a]]:
                    continue
                for b in range(a + 1, len(loc)):
                    if alive[loc[b]] and r2[a, b] > r2max:
                        alive[loc[b]] = False
        keep[idx[~alive]] = False
    return keep


def select_markers(dos_tr: IntArray, pop_idx_tr: IntArray, pops_list: Sequence[str],
                   sup_of_pop: Mapping[str, str], chrom: IntArray, n_want: int,
                   pruned_mask: BoolArray, f_tr: FloatArray) -> IntArray:
    """Equal shares of n_want from each of the five within-superpopulation
    informativeness rankings plus one global ranking, deduped."""
    cand = np.flatnonzero(pruned_mask)
    rankings = []
    for sp in SUPERPOPS:
        ks = [i for i, p in enumerate(pops_list) if sup_of_pop[p] == sp]
        In = informativeness(f_tr[ks][:, cand])
        rankings.append(cand[np.argsort(-In)])
    In = informativeness(f_tr[:, cand])
    rankings.append(cand[np.argsort(-In)])
    chosen: list[int] = []
    seen: set[int] = set()
    ptr = [0] * len(rankings)
    while len(chosen) < n_want:
        progress = False
        for r in range(len(rankings)):
            while ptr[r] < len(rankings[r]):
                m = int(rankings[r][ptr[r]])
                ptr[r] += 1
                if m not in seen:
                    seen.add(m)
                    chosen.append(m)
                    progress = True
                    break
            if len(chosen) >= n_want:
                break
        if not progress:
            break
    return np.array(sorted(chosen))


# ─────────────────── scoring ───────────────────
def loglik(G: FloatArray, f: FloatArray) -> FloatArray:
    """(n, K) log-likelihood of unphased genotype counts under per-population
    binomial. Binomial coefficient dropped (constant in K)."""
    lf = np.log(np.clip(f, EPS, 1 - EPS))
    l1 = np.log(np.clip(1 - f, EPS, 1 - EPS))
    return G @ (lf - l1).T + 2.0 * l1.sum(axis=1)[None, :]


def posterior(ll: FloatArray, T: float = 1.0) -> FloatArray:
    z = ll * T
    z = z - z.max(axis=1, keepdims=True)
    e = np.exp(z)
    return e / e.sum(axis=1, keepdims=True)


def wilson(k: int, n: int, z: float = 1.96) -> Interval:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def margins(G: FloatArray, fpop: FloatArray, topn: int | None = None) -> tuple[FloatArray, FloatArray]:
    """best 50/50 two-population mixture logL - best single-population logL.
    With topn, only pairs among that sample's topn single populations are
    searched (what a <2 s pure-Python tool can afford).

    (Module level, not nested in `main` as in `study.py`: the clustered-dropout cells call
    it too, and test 18(d) calls it directly.)"""
    lls = loglik(G, fpop)
    single = lls.max(axis=1)
    if topn is None:
        pairs = [(i, j) for i in range(lls.shape[1])
                 for j in range(i + 1, lls.shape[1])]
        fm = np.stack([(fpop[i] + fpop[j]) / 2 for i, j in pairs])
        return loglik(G, fm).max(axis=1) - single, lls
    out = np.empty(len(G))
    for q in range(len(G)):
        ks = np.argsort(-lls[q])[:topn]
        fm = np.stack([(fpop[a] + fpop[b]) / 2
                       for ai, a in enumerate(ks) for b in ks[ai + 1:]])
        out[q] = loglik(G[q:q + 1], fm).max()
    return out - single, lls


# ─────────────────── the rule that ships ───────────────────
def group_posterior_rows(P: FloatArray, gmap: IntArray, group_ids: Sequence[str]) -> list[dict[str, float]]:
    """Per held-out sample, `{group_id: summed tempered posterior}` - the input `classify`
    and `shipped_rule` take, and the same sum the runtime's `score` computes."""
    rows = []
    for q in range(len(P)):
        d = dict.fromkeys(group_ids, 0.0)
        for k, p in enumerate(P[q]):
            d[group_ids[gmap[k]]] += float(p)
        rows.append(d)
    return rows


def shipped_rule(group_posteriors: Sequence[Mapping[str, float]],
                 margins_per_marker: Sequence[float], true_groups: Sequence[str],
                 admix_threshold: float, group_threshold: float) -> ShippedRuleResult:
    """Accuracy of the rule that ships, aggregated by TRUE group (spec stage 3 edit 3).

    One classifier: every sample goes through `mcp_server.finer_ancestry.classify`, so these
    figures cannot drift from the runtime's behaviour. `n_flagged_reported` counts the D19
    exception (a flagged genome answered because its top group is the Americas group); it is
    a subset of `n_placed`, and such a sample is counted as *incorrect* unless the Americas
    group is also its true group.
    """
    if not (len(group_posteriors) == len(margins_per_marker) == len(true_groups)):
        raise ValueError("shipped_rule was given different numbers of posteriors, margins "
                         "and true groups")
    groups = sorted({g for post in group_posteriors for g in post} | set(true_groups))
    zero: HeldOutCounts = {"n": 0, "n_placed": 0, "n_flagged": 0, "n_flagged_reported": 0,
                           "n_not_placed": 0, "n_correct_placed": 0}
    rows = {g: zero.copy() for g in groups}
    if not rows:
        raise KeyError("n_placed")
    total = zero.copy()
    for post, margin, truth in zip(group_posteriors, margins_per_marker, true_groups, strict=True):
        outcome, group, flagged_reported = classify(post, margin, admix_threshold,
                                                    group_threshold)
        row = rows[truth]
        for d in (row, total):
            d["n"] += 1
            if outcome == "placed":
                d["n_placed"] += 1
                d["n_flagged_reported"] += int(flagged_reported)
                d["n_correct_placed"] += int(group == truth)
            elif outcome == "flagged":
                d["n_flagged"] += 1
            else:
                d["n_not_placed"] += 1

    def finish(d: HeldOutCounts) -> HeldOutResult:
        return {
            **d,
            "top1_placed": d["n_correct_placed"] / d["n_placed"] if d["n_placed"] else None,
            "ci_placed": (list(wilson(d["n_correct_placed"], d["n_placed"]))
                          if d["n_placed"] else None),
        }

    return {"per_group": {g: finish(r) for g, r in rows.items()},
            "overall": finish(total)}


# ─────────────────── clustered dropout (D16) ───────────────────
def dropout_rng(scheme: str, frac: float, rep_i: int, fold_i: int, seed: int = SEED) -> np.random.Generator:
    """One generator per (scheme, fraction, repetition, fold).

    The fold index is part of the seed on purpose: without it every fold of a repetition
    loses the same markers, and the experiment measures one draw five times instead of five
    independent ones (test 18(d) pins it).
    """
    return np.random.default_rng([seed, DROPOUT_SCHEMES.index(scheme),
                                  int(round(frac * 100)), rep_i, fold_i])


def dropout_keep(scheme: str, frac: float, rng: np.random.Generator, chrom: IntArray, pos: IntArray) -> IntArray:
    """Indices of one fold's selected markers that survive one draw, for one scheme
    (spec stage 3 edit 6). The draw is made on this fold's own markers, so folds with
    different selections lose different regions."""
    n = len(pos)
    if scheme == "contiguous_blocks":
        order = np.lexsort((pos, chrom))
        k = int(round(frac * n))
        start = int(rng.integers(0, max(1, n - k + 1)))
        drop = set(order[start:start + k].tolist())
    elif scheme == "whole_chromosomes":
        drop = set()
        for c in rng.permutation(np.unique(chrom)):
            if len(drop) >= frac * n:
                break
            drop.update(np.flatnonzero(chrom == c).tolist())
    elif scheme == "random":
        k = int(round(frac * n))
        drop = set(rng.choice(n, size=k, replace=False).tolist())
    else:
        raise ValueError(f"unknown dropout scheme {scheme!r}")
    return np.array([i for i in range(n) if i not in drop], dtype=int)


def dropout_cell(scheme: str, frac: float, rep_i: int, folds: Sequence[DropoutFold], *,
                 temper: float, admix_threshold: float, group_threshold: float,
                 gmap: IntArray, group_ids: Sequence[str], seed: int = SEED) -> tuple[ShippedRuleResult, float]:
    """One repetition of one (scheme, fraction) cell: every held-out sample scored once,
    each under its own fold's draw.

    The likelihoods, tempered posteriors, group posteriors and top-six mixture margin are
    **recomputed on the markers that remain**, and the margin is divided by the number of
    markers that remain - what the runtime does when a genome misses markers (6.1). Using
    the full-panel mean instead would understate the margin by the dropped share and move
    the flag rate, so test 18(d) pins the divisor.
    """
    posts: list[dict[str, float]] = []
    margins_per_marker: list[float] = []
    truth: list[str] = []
    removed = selected = 0
    for fi, fold in enumerate(folds):
        rng = dropout_rng(scheme, frac, rep_i, fi, seed=seed)
        keep = dropout_keep(scheme, frac, rng, fold["chrom"], fold["pos"])
        selected += len(fold["pos"])
        removed += len(fold["pos"]) - len(keep)
        if not len(keep):
            raise ValueError(f"dropout scheme {scheme} at fraction {frac} left fold {fi} "
                             "with no markers: there is nothing to score")
        G = fold["G"][:, keep]
        fsub = fold["f"][:, keep]
        ll = loglik(G, fsub)
        m, _ = margins(G, fsub, topn=MIX_TOPN)
        posts.extend(group_posterior_rows(posterior(ll, temper), gmap, group_ids))
        margins_per_marker.extend(float(x / len(keep)) for x in m)
        truth.extend(fold["truth"])
    out = shipped_rule(posts, margins_per_marker, truth, admix_threshold, group_threshold)
    return out, removed / selected


def dropout_folds(dos: IntArray, pos: IntArray, chrom: IntArray, fold: IntArray,
                  store: Sequence[TrainedFold], main_n: int, pop_idx: IntArray,
                  gmap: IntArray, group_ids: Sequence[str]) -> list[DropoutFold]:
    """The held-out data of each fold, with that fold's own selected markers."""
    folds: list[DropoutFold] = []
    for f in range(NFOLD):
        te = np.flatnonzero(fold == f)
        mk = store[f].markers[main_n]
        folds.append({"G": dos[te][:, mk].astype(np.float64),
                      "f": store[f].f[:, mk],
                      "chrom": chrom[mk], "pos": pos[mk],
                      "truth": [group_ids[gmap[pop_idx[i]]] for i in te]})
    return folds


@dataclass(frozen=True)
class StudySamples:
    dos: IntArray
    hapA: IntArray
    hapB: IntArray
    pos: IntArray
    chrom: IntArray
    pops: Strings
    sups: Strings
    pops_list: list[str]
    pop_idx: IntArray
    sup_of_pop: dict[str, str]


@dataclass(frozen=True)
class ReferenceGroups:
    names: list[str]
    mapping: IntArray
    truth: IntArray


class CalibrationBin(TypedDict):
    bin: list[float]
    n: int
    mean_conf: float
    empirical_acc: float


class GroupAccuracy(TypedDict):
    n: int
    top1: float
    ci: Interval


class PosteriorGroupAccuracy(GroupAccuracy):
    worst: list[tuple[str, int]]


class GroupPosteriorComparison(TypedDict):
    groups: list[str]
    matrix: list[list[int]]
    overall: float
    overall_ci: Interval
    per_group: dict[str, PosteriorGroupAccuracy]


class GroupCalibration(TypedDict):
    bins: list[CalibrationBin]
    ece: float
    accuracy: float
    mean_confidence: float


class AbstentionPoint(TypedDict):
    threshold: float
    coverage: float
    accuracy_when_reported: float | None
    ci: Interval | None


class GroupComparisonReport(TypedDict):
    calibration_groups_tempered: GroupCalibration
    confusion_groups_posterior: GroupPosteriorComparison
    abstention: list[AbstentionPoint]


class StudyMetadata(TypedDict):
    n_samples: int
    n_pool_markers: int
    chroms: list[str]
    pops: list[str]
    sup_of_pop: dict[str, str]
    pop_counts: dict[str, int]
    r2_max: float
    maf_min: float
    smooth: float
    nfold: int
    main_n: int
    marker_counts: list[int]
    group_threshold: float
    fold_sizes: NotRequired[list[int]]
    n_maf_pass: NotRequired[list[int]]
    n_after_prune: NotRequired[list[int]]
    total_runtime_s: NotRequired[float]
    stage_seconds: NotRequired[dict[str, float]]
    peak_rss_mb: NotRequired[float]


class GapResult(TypedDict):
    n: int
    nearest_calls: list[tuple[str, int]]
    median_posterior: float
    flagged_by_rule: float


class SimulationRow(TypedDict):
    top: str
    top_group: str
    post: float
    margin_per_marker: float
    top6_margin_per_marker: float


class SimulationResult(TypedDict):
    n: int
    B_fraction: float
    top_pop_calls: list[tuple[str, int]]
    top_group_calls: list[tuple[str, int]]
    frac_called_one_of_the_two_parent_pops: float
    median_posterior: float
    median_margin_per_marker: float
    flagged_by_rule: float
    flagged_by_shipped_rule: float


def _load_study(work: Path, chroms: Sequence[str], sample_panel: Path) -> StudySamples:
    """Read the extracted pool and align each sample to its reference population."""
    h0, h1, pos, chrom, _, pops, sups = load(work, chroms, sample_panel)
    dos = (h0 + h1).T.copy()                     # (N samples, M markers)
    hapA = h0.T.copy()
    hapB = h1.T.copy()
    del h0, h1

    pops_list = sorted({str(p) for p in pops})
    pop_idx = np.array([pops_list.index(p) for p in pops])
    sup_of_pop = {}
    for p, s in zip(pops, sups, strict=True):
        sup_of_pop[str(p)] = str(s)
    return StudySamples(dos, hapA, hapB, pos, chrom, pops, sups, pops_list, pop_idx, sup_of_pop)


def _stratified_folds(pop_idx: IntArray, K: int) -> IntArray:
    """Assign samples to folds within population before fitting any model."""
    N = len(pop_idx)
    fold = np.zeros(N, dtype=int)
    for k in range(K):
        idx = np.flatnonzero(pop_idx == k)
        idx = RNG.permutation(idx)
        fold[idx] = np.arange(len(idx)) % NFOLD
    return fold


def _train_folds(data: StudySamples, fold: IntArray, marker_counts: Sequence[int]) -> list[TrainedFold]:
    """Estimate frequencies, prune LD and rank markers from training data only."""
    dos, pop_idx, chrom = data.dos, data.pop_idx, data.chrom
    pops_list, sup_of_pop = data.pops_list, data.sup_of_pop
    K = len(pops_list)
    store = []
    for f in range(NFOLD):
        tr = fold != f
        dtr = dos[tr]
        ftr_all, _ = allele_freqs(dtr, pop_idx[tr], K)
        maf = dtr.mean(axis=0) / 2.0
        ok = (maf >= MAF_MIN) & (maf <= 1 - MAF_MIN)
        t1 = time.time()
        pruned = ld_prune(dtr, chrom, ok)
        log(f"fold {f}: {ok.sum()} MAF-pass, {pruned.sum()} after LD prune "
            f"r2<{R2_MAX} ({time.time()-t1:.0f}s)")
        markers = {nm: select_markers(dtr, pop_idx[tr], pops_list, sup_of_pop,
                                      chrom, nm, pruned, ftr_all)
                   for nm in marker_counts}
        store.append(TrainedFold(pruned, ftr_all, int(ok.sum()), int(pruned.sum()), markers))
    return store


def _held_out_predictions(data: StudySamples, fold: IntArray, store: Sequence[TrainedFold],
                          marker_counts: Sequence[int]) -> tuple[
    dict[int, FloatArray], dict[str, dict[str, float | Interval]]
]:
    """Score held-out samples with the marker selection and frequencies of their training fold."""
    dos, pop_idx = data.dos, data.pop_idx
    pops_list, sup_of_pop = data.pops_list, data.sup_of_pop
    K = len(pops_list)
    N = len(dos)
    sups = data.sups
    curve: dict[str, dict[str, float | Interval]] = {}
    preds: dict[int, FloatArray] = {}  # marker count -> held-out likelihoods
    for nm in marker_counts:
        LL = np.zeros((N, K))
        for f in range(NFOLD):
            te = fold == f
            mk = store[f].markers[nm]
            LL[te] = loglik(dos[te][:, mk].astype(np.float64),
                            store[f].f[:, mk])
        preds[nm] = LL
        top = LL.argmax(axis=1)
        acc = float((top == pop_idx).mean())
        top2 = np.argsort(-LL, axis=1)[:, :2]
        acc2 = float(np.mean([pop_idx[i] in top2[i] for i in range(N)]))
        sup_pred = np.array([sup_of_pop[pops_list[t]] for t in top])
        sacc = float((sup_pred == sups).mean())
        # oracle-continent: restrict candidates to the true superpopulation
        okc = 0
        for i in range(N):
            ks = [k for k, p in enumerate(pops_list)
                  if sup_of_pop[p] == sups[i]]
            okc += int(ks[int(np.argmax(LL[i, ks]))] == pop_idx[i])
        log(f"  n_markers={nm}: 26-pop top1={acc:.4f} top2={acc2:.4f} "
            f"superpop={sacc:.4f} within-continent(oracle)={okc/N:.4f}")
        curve[str(nm)] = {
            "pop26_top1": acc, "pop26_ci": wilson(int((top == pop_idx).sum()), N),
            "pop26_top2": acc2,
            "superpop_top1": sacc,
            "superpop_ci": wilson(int((sup_pred == sups).sum()), N),
            "within_continent_oracle_top1": okc / N,
            "within_continent_oracle_ci": wilson(okc, N),
            "n_markers_requested": nm,
            "n_markers_used_mean": float(np.mean([len(store[f].markers[nm])
                                                  for f in range(NFOLD)]))}
    return preds, curve


def _population_confusions(data: StudySamples, top: IntArray) -> dict[str, object]:
    """Count population and superpopulation calls in their original reference order."""
    pop_idx, sups = data.pop_idx, data.sups
    pops_list, sup_of_pop = data.pops_list, data.sup_of_pop
    K = len(pops_list)
    res: dict[str, object] = {}
    # ---- confusion matrix, 26 pops ----
    conf = np.zeros((K, K), dtype=int)
    for t, p in zip(top, pop_idx, strict=True):
        conf[p, t] += 1
    res["confusion26"] = {"pops": pops_list, "matrix": conf.tolist()}
    per_pop: dict[str, object] = {}
    res["per_pop26"] = per_pop
    for k, p in enumerate(pops_list):
        n = conf[k].sum()
        per_pop[p] = {
            "n": int(n), "top1": float(conf[k, k] / n),
            "ci": wilson(int(conf[k, k]), int(n)),
            "worst_confusion": sorted(
                [(pops_list[j], int(conf[k, j])) for j in range(K) if j != k],
                key=lambda x: -x[1])[:3]}

    # ---- superpopulation level ----
    sup_pred = np.array([sup_of_pop[pops_list[t]] for t in top])
    sconf = np.zeros((5, 5), dtype=int)
    for tp, p in zip(sup_pred, sups, strict=True):
        sconf[SUPERPOPS.index(p), SUPERPOPS.index(tp)] += 1
    res["confusion_super"] = {"pops": SUPERPOPS, "matrix": sconf.tolist()}
    res["per_super"] = {s: {"n": int(sconf[i].sum()),
                            "top1": float(sconf[i, i] / sconf[i].sum()),
                            "ci": wilson(int(sconf[i, i]), int(sconf[i].sum()))}
                        for i, s in enumerate(SUPERPOPS)}
    return res


def _partition_confusion(data: StudySamples, top: IntArray) -> tuple[list[list[str]], dict[str, object]]:
    """Measure the fixed partition after mapping the top population call to its group."""
    pops, pops_list = data.pops, data.pops_list
    N = len(pops)
    res: dict[str, object] = {}
    # ---- merged "resolvable groups": agglomerative merge of most confusable ----
    def eval_groups(groups: Sequence[Sequence[str]]) -> tuple[IntArray, dict[str, GroupAccuracy], float]:
        gof = {}
        for i, g in enumerate(groups):
            for p in g:
                gof[p] = i
        gt = np.array([gof[str(p)] for p in pops])
        pr = np.array([gof[pops_list[t]] for t in top])
        ng = len(groups)
        C = np.zeros((ng, ng), dtype=int)
        for a, b in zip(gt, pr, strict=True):
            C[a, b] += 1
        per: dict[str, GroupAccuracy] = {}
        for i, g in enumerate(groups):
            n = C[i].sum()
            per["+".join(sorted(g))] = {"n": int(n),
                                        "top1": float(C[i, i] / n) if n else 0.0,
                                        "ci": wilson(int(C[i, i]), int(n))}
        return C, per, float((gt == pr).mean())

    # The shipped partition, fixed by D1/D23: nothing is derived from the data here, so
    # there is no merge log, no cut and no second candidate (spec stage 3 edit 7).
    CANDIDATES = {
        # refined13 = South Asia split in two along the real
        # north/south axis; BEB stays with GIH+PJL because a singleton group is
        # penalised by the group-posterior sum.
        "refined13": [["ACB", "ASW", "ESN", "YRI"], ["GWD"], ["MSL"], ["LWK"],
                      ["BEB", "GIH", "PJL"], ["ITU", "STU"],
                      ["CDX", "KHV"], ["CHB", "CHS"], ["JPT"], ["CEU", "GBR"],
                      ["IBS", "TSI"], ["FIN"], ["CLM", "MXL", "PEL", "PUR"]],
    }
    candidates: dict[str, object] = {}
    res["candidate_partitions"] = candidates
    for name, gs in CANDIDATES.items():
        Cs, pers, accs = eval_groups([list(g) for g in gs])
        candidates[name] = {
            "n_groups": len(gs),
            "groups": ["+".join(sorted(g)) for g in gs],
            "matrix": Cs.tolist(), "overall": accs,
            "overall_ci": wilson(int(round(accs * N)), N), "per_group": pers,
            "min_group_top1": min(v["top1"] for v in pers.values())}
        log(f"  partition {name} ({len(gs)} groups): overall {accs:.4f} "
            f"min group {min(v['top1'] for v in pers.values()):.3f}")

    # the partition the rest of the study (calibration, missingness, admixture, the
    # shipped thresholds) is reported for: the only one there is
    chosen_groups = [list(g) for g in CANDIDATES[SHIP_PARTITION]]
    res["ship_partition"] = SHIP_PARTITION
    Cc, perc, accc = eval_groups(chosen_groups)
    res["confusion_groups"] = {"groups": ["+".join(sorted(g)) for g in chosen_groups],
                               "matrix": Cc.tolist(), "overall": accc,
                               "per_group": perc}
    log(f"reporting downstream results for partition {SHIP_PARTITION} "
        f"({len(chosen_groups)} groups, overall {accc:.4f})")
    return chosen_groups, res


def _ece(p_max: FloatArray, correct: FloatArray, nbins: int = 10) -> tuple[list[CalibrationBin], float]:
    bins = np.clip((p_max * nbins).astype(int), 0, nbins - 1)
    rows: list[CalibrationBin] = []
    tot = 0.0
    for b in range(nbins):
        s = bins == b
        if not s.any():
            continue
        rows.append({"bin": [b / nbins, (b + 1) / nbins],
                     "n": int(s.sum()),
                     "mean_conf": float(p_max[s].mean()),
                     "empirical_acc": float(correct[s].mean())})
        tot += s.sum() / len(p_max) * abs(p_max[s].mean() -
                                          correct[s].mean())
    return rows, float(tot)


def _fit_temperature(ll: FloatArray, truth: IntArray) -> float:
    best, bT = 1e18, 1.0
    for T in np.exp(np.linspace(math.log(1e-5), math.log(1.0), 160)):
        p = posterior(ll, T)
        nll = -np.log(np.clip(p[np.arange(len(truth)), truth], 1e-12, 1)).mean()
        if nll < best:
            best, bT = nll, T
    return float(bT)


def _calibrate(LL: FloatArray, pop_idx: IntArray, fold: IntArray) -> tuple[FloatArray, list[float], dict[str, object]]:
    """Fit each temperature on the other folds and report raw and tempered calibration."""
    res: dict[str, object] = {}
    top = LL.argmax(axis=1)
    correct26 = (top == pop_idx).astype(float)
    P1 = posterior(LL, 1.0)
    rows, e1 = _ece(P1.max(axis=1), correct26)
    res["calibration_T1"] = {"bins": rows, "ece": e1,
                             "mean_confidence": float(P1.max(axis=1).mean()),
                             "accuracy": float(correct26.mean())}
    Ts, Pt = [], np.zeros_like(P1)
    for f in range(NFOLD):
        other = fold != f
        T = _fit_temperature(LL[other], pop_idx[other])
        Ts.append(T)
        Pt[fold == f] = posterior(LL[fold == f], T)
    rows, e2 = _ece(Pt.max(axis=1), correct26)
    res["calibration_tempered"] = {"T_per_fold": Ts, "T_mean": float(np.mean(Ts)),
                                   "bins": rows, "ece": e2,
                                   "mean_confidence": float(Pt.max(axis=1).mean())}
    log(f"ECE 26-pop: raw {e1:.3f} -> tempered {e2:.3f} (T~{np.mean(Ts):.4f})")
    return Pt, Ts, res


def _group_comparison(data: StudySamples, Pt: FloatArray,
                      chosen_groups: Sequence[Sequence[str]]) -> tuple[ReferenceGroups, GroupComparisonReport]:
    """Evaluate summed group posteriors, group co-calibration and abstention."""
    N = len(data.pops)
    K = len(data.pops_list)
    pops_list, pop_idx = data.pops_list, data.pop_idx
    gmap = np.zeros(K, dtype=int)
    for i, g in enumerate(chosen_groups):
        for p in g:
            gmap[pops_list.index(p)] = i
    NG = len(chosen_groups)
    def group_post(P: FloatArray) -> FloatArray:
        Q = np.zeros((len(P), NG))
        for i in range(NG):
            Q[:, i] = P[:, gmap == i].sum(axis=1)
        return Q
    Qt = group_post(Pt)
    gtop = Qt.argmax(axis=1)
    gtruth = np.array([gmap[pop_idx[i]] for i in range(N)])
    correctg = (gtop == gtruth).astype(float)
    rows, eg = _ece(Qt.max(axis=1), correctg)
    calibration: GroupCalibration = {"bins": rows, "ece": eg,
                                          "accuracy": float(correctg.mean()),
                                          "mean_confidence": float(Qt.max(axis=1).mean())}
    # the confusion the shipped rule would actually produce: argmax of the
    # summed group posterior (not the 26-pop argmax mapped up)
    gnames = ["+".join(sorted(g)) for g in chosen_groups]
    Cg = np.zeros((NG, NG), dtype=int)
    for a, b in zip(gtruth, gtop, strict=True):
        Cg[a, b] += 1
    confusion: GroupPosteriorComparison = {
        "groups": gnames, "matrix": Cg.tolist(),
        "overall": float(correctg.mean()),
        "overall_ci": wilson(int(correctg.sum()), N),
        "per_group": {gnames[i]: {"n": int(Cg[i].sum()),
                                  "top1": float(Cg[i, i] / Cg[i].sum()),
                                  "ci": wilson(int(Cg[i, i]), int(Cg[i].sum())),
                                  "worst": sorted(
                                      [(gnames[j], int(Cg[i, j]))
                                       for j in range(NG) if j != i],
                                      key=lambda x: -x[1])[:2]}
                      for i in range(NG)}}
    # abstention curve on the group posterior
    abstention: list[AbstentionPoint] = []
    for thr in [0.0, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95]:
        s = Qt.max(axis=1) >= thr
        abstention.append({
            "threshold": thr, "coverage": float(s.mean()),
            "accuracy_when_reported": float(correctg[s].mean()) if s.any() else None,
            "ci": wilson(int(correctg[s].sum()), int(s.sum())) if s.any() else None})
    return ReferenceGroups(gnames, gmap, gtruth), {
        "calibration_groups_tempered": calibration,
        "confusion_groups_posterior": confusion, "abstention": abstention,
    }


def _pool_depth(data: StudySamples, fold: IntArray,
                store: Sequence[TrainedFold], groups: ReferenceGroups,
                chroms: Sequence[str]) -> dict[str, dict[str, float]]:
    """Compare marker pool depths at fixed selection counts."""
    dos, pop_idx, chrom = data.dos, data.pop_idx, data.chrom
    pops_list, sup_of_pop = data.pops_list, data.sup_of_pop
    K = len(pops_list)
    gmap, gtruth = groups.mapping, groups.truth
    N = len(dos)
    rows: dict[str, dict[str, float]] = {}
    for sub in (["22"], ["21", "22"], ["20", "21", "22"]):
        subset = np.isin(chrom, [int(c) for c in sub])
        if not subset.any() or sorted(sub) != sorted(set(sub) & set(chroms)):
            continue
        for nm in (500, 2000):
            LLp = np.zeros((N, K))
            nused, pool = [], []
            for f in range(NFOLD):
                te = fold == f
                pr = store[f].pruned & subset
                pool.append(int(pr.sum()))
                mk = select_markers(dos[fold != f], pop_idx[fold != f], pops_list,
                                    sup_of_pop, chrom, nm, pr, store[f].f)
                nused.append(len(mk))
                LLp[te] = loglik(dos[te][:, mk].astype(np.float64),
                                 store[f].f[:, mk])
            t = LLp.argmax(axis=1)
            rows[f"chr{'+'.join(sub)}_n{nm}"] = {
                "pruned_pool_mean": float(np.mean(pool)),
                "n_markers_mean": float(np.mean(nused)),
                "pop26_top1": float((t == pop_idx).mean()),
                "group_top1": float((gmap[t] == gtruth).mean())}
            log(f"  pool chr{'+'.join(sub)} (pruned {np.mean(pool):.0f}) n={nm}: "
                f"26-pop {(t == pop_idx).mean():.4f} "
                f"group {(gmap[t] == gtruth).mean():.4f}")
    return rows


def _missingness(data: StudySamples, fold: IntArray,
                 store: Sequence[TrainedFold], groups: ReferenceGroups,
                 main_n: int) -> dict[str, object]:
    """Measure the effect of replacing missed calls by zero ALT copies."""
    gmap, gtruth = groups.mapping, groups.truth
    dos, pop_idx = data.dos, data.pop_idx
    N = len(dos)
    gnames = groups.names
    NG = len(gnames)
    rows: dict[str, object] = {}
    for rate in [0.0, 0.02, 0.05, 0.10]:
        ok26 = ok_g = 0
        for f in range(NFOLD):
            te = np.flatnonzero(fold == f)
            mk = store[f].markers[main_n]
            G = dos[te][:, mk].astype(np.float64)
            if rate > 0:
                drop = RNG.random(G.shape) < rate
                G = np.where(drop, 0.0, G)
            ll = loglik(G, store[f].f[:, mk])
            t = ll.argmax(axis=1)
            ok26 += int((t == pop_idx[te]).sum())
            ok_g += int((gmap[t] == gtruth[te]).sum())
        gcall = np.zeros(NG, dtype=int)
        for f in range(NFOLD):
            te = np.flatnonzero(fold == f)
            mk = store[f].markers[main_n]
            G = dos[te][:, mk].astype(np.float64)
            if rate > 0:
                G = np.where(RNG.random(G.shape) < rate, 0.0, G)
            for t in loglik(G, store[f].f[:, mk]).argmax(axis=1):
                gcall[gmap[t]] += 1
        rows[f"{rate:.2f}"] = {
            "pop26_top1": ok26 / N, "pop26_ci": wilson(ok26, N),
            "group_top1": ok_g / N, "group_ci": wilson(ok_g, N),
            "group_call_share": {gnames[i]: round(float(gcall[i] / N), 4)
                                 for i in range(NG)}}
        log(f"  missing {rate:.0%}: 26-pop {ok26/N:.4f}  group {ok_g/N:.4f}")
    return rows


def _margin_calibration(data: StudySamples, fold: IntArray,
                        store: Sequence[TrainedFold], main_n: int) -> tuple[FloatArray, float, dict[str, object]]:
    """Set the flag threshold and compare top-six and all-pair margins on the same samples."""
    dos, pops, sups = data.dos, data.pops, data.sups
    pops_list = data.pops_list
    N = len(dos)
    res: dict[str, object] = {}
    marg_pure = np.zeros(N)
    marg_top6 = np.zeros(N)
    for f in range(NFOLD):
        te = np.flatnonzero(fold == f)
        mk = store[f].markers[main_n]
        G = dos[te][:, mk].astype(np.float64)
        marg_pure[te], _ = margins(G, store[f].f[:, mk])
        marg_top6[te], _ = margins(G, store[f].f[:, mk], topn=MIX_TOPN)
    nmk = float(np.mean([len(store[f].markers[main_n]) for f in range(NFOLD)]))
    comparison = {
        "max_abs_diff_per_marker": float(np.abs(marg_pure - marg_top6).max() / nmk),
        "frac_identical": float(np.isclose(marg_pure, marg_top6).mean()),
        "pearson_r": float(np.corrcoef(marg_pure, marg_top6)[0, 1])}
    # does the cheaper search ever change the flag? (threshold set below on the
    # full search, so compare decisions at that same threshold)
    _thr0 = float(np.quantile(
        marg_pure[(sups != "AMR") & ~np.isin(pops, ["ASW", "ACB"])] / nmk, 0.95))
    comparison["flag_disagreement_rate"] = float(
        ((marg_pure / nmk > _thr0) != (marg_top6 / nmk > _thr0)).mean())
    res["admix_margin_top6_vs_full"] = comparison
    res["admix_margin_pure"] = {
        "per_marker_quantiles": {q: float(np.quantile(marg_pure, q) / nmk)
                                 for q in (0.5, 0.9, 0.95, 0.99)},
        "by_superpop": {s: {"median_per_marker": float(np.median(marg_pure[sups == s]) / nmk),
                            "q95_per_marker": float(np.quantile(marg_pure[sups == s], 0.95) / nmk)}
                        for s in SUPERPOPS},
        "by_pop": {p: float(np.median(marg_pure[pops == p]) / nmk) for p in pops_list},
        "n_markers_mean": nmk}
    # threshold at 5% false alarm on the reference populations that are not
    # themselves recently admixed (all AMR, plus ASW and ACB, are excluded:
    # 1000G documents them as recently admixed)
    ADMIXED_REF = {"ASW", "ACB"}
    unadm = (sups != "AMR") & ~np.isin(pops, list(ADMIXED_REF))
    thr = float(np.quantile(marg_pure[unadm] / nmk, 0.95))
    res["admix_threshold_per_marker"] = thr
    res["admix_false_alarm"] = {
        "threshold_per_marker": thr,
        "calibration_set": "all pops except AMR superpopulation, ASW and ACB",
        "n_calibration": int(unadm.sum()),
        "unadmixed_reference_pops": float((marg_pure[unadm] / nmk > thr).mean()),
        "all_2504": float((marg_pure / nmk > thr).mean()),
        "admixed_reference_pops_flagged":
            float((marg_pure[~unadm] / nmk > thr).mean()),
        "by_superpop": {s: float((marg_pure[sups == s] / nmk > thr).mean())
                        for s in SUPERPOPS},
        "by_pop": {p: float((marg_pure[pops == p] / nmk > thr).mean())
                   for p in pops_list}}
    return marg_top6 / nmk, thr, res


def _recombine(hA: IntArray, hB: IntArray, p: IntArray, c: IntArray) -> IntArray:
    """One gamete from two haplotypes, Poisson crossovers at 1 cM/Mb
    (vectorised); independent phase at each chromosome start."""
    M = len(p)
    d = np.diff(p) / 1e8                      # Morgans between markers
    pr = 0.5 * (1 - np.exp(-2 * d))
    sw = RNG.random(M - 1) < pr
    newc = c[1:] != c[:-1]
    sw = np.where(newc, RNG.random(M - 1) < 0.5, sw)
    which = np.concatenate([[RNG.random() < 0.5], sw]).cumsum() % 2
    return np.where(which.astype(bool), hB, hA)


def _simulate_admixture(data: StudySamples, fold: IntArray,
                        store: Sequence[TrainedFold], groups: ReferenceGroups,
                        main_n: int, temper: float, thr: float) -> dict[str, SimulationResult]:
    """Measure F1 and backcross flag rates using held-out parents."""
    hapA, hapB = data.hapA, data.hapB
    pops, pops_list = data.pops, data.pops_list
    pos, chrom = data.pos, data.chrom
    gmap = groups.mapping
    sim: dict[str, SimulationResult] = {}
    pairs_to_try = [("CEU", "CHB"), ("CEU", "YRI"), ("YRI", "CHB"),
                    ("CEU", "GIH"), ("FIN", "TSI"), ("CEU", "GBR"),
                    ("CHB", "JPT"), ("GIH", "PJL"), ("YRI", "LWK"),
                    ("TSI", "GIH"), ("CEU", "TSI"), ("IBS", "YRI")]
    for A, B in pairs_to_try:
        for gen, frac in (("F1", 0.5), ("backcross", 0.25)):
            rows: list[SimulationRow] = []
            for f in range(NFOLD):
                te = np.flatnonzero(fold == f)
                mk = store[f].markers[main_n]
                mp, mc = pos[mk], chrom[mk]
                fa = [i for i in te if str(pops[i]) == A]
                fb = [i for i in te if str(pops[i]) == B]
                n = min(len(fa), len(fb))
                if n == 0:
                    continue
                genotypes = []
                for i in range(n):
                    ga = _recombine(hapA[fa[i]][mk].astype(np.int8),
                                   hapB[fa[i]][mk].astype(np.int8), mp, mc)
                    gb = _recombine(hapA[fb[i]][mk].astype(np.int8),
                                   hapB[fb[i]][mk].astype(np.int8), mp, mc)
                    if frac == 0.5:
                        genotypes.append(ga + gb)
                    else:               # F1(ga,gb) crossed back to a pure A
                        j = fa[(i + 1) % n]
                        g2 = _recombine(hapA[j][mk].astype(np.int8),
                                       hapB[j][mk].astype(np.int8), mp, mc)
                        genotypes.append(_recombine(ga, gb, mp, mc) + g2)
                G = np.stack(genotypes).astype(np.float64)
                m, lls = margins(G, store[f].f[:, mk])
                # D32: the same genomes under the margin the tool actually computes (the
                # top-six search, MIX_TOPN), so the qualifier the user is shown describes
                # the shipped rule and not the full 325-pair search.
                m6 = margins(G, store[f].f[:, mk], topn=MIX_TOPN)[0]
                P = posterior(lls, temper)
                t = lls.argmax(axis=1)
                for i in range(n):
                    rows.append({"top": pops_list[t[i]],
                                 "top_group": groups.names[gmap[t[i]]],
                                 "post": float(P[i].max()),
                                 "margin_per_marker": float(m[i] / len(mk)),
                                 "top6_margin_per_marker": float(m6[i] / len(mk))})
            if not rows:
                continue
            cnt = Counter(r["top"] for r in rows)
            gcnt = Counter(r["top_group"] for r in rows)
            key = f"{A}x{B}:{gen}"
            sim[key] = {
                "n": len(rows), "B_fraction": frac,
                "top_pop_calls": cnt.most_common(6),
                "top_group_calls": gcnt.most_common(6),
                "frac_called_one_of_the_two_parent_pops":
                    float(sum(1 for r in rows if r["top"] in (A, B)) / len(rows)),
                "median_posterior": float(np.median([r["post"] for r in rows])),
                "median_margin_per_marker":
                    float(np.median([r["margin_per_marker"] for r in rows])),
                "flagged_by_rule": float(np.mean([r["margin_per_marker"] > thr
                                                  for r in rows])),
                "flagged_by_shipped_rule":
                    float(np.mean([r["top6_margin_per_marker"] > thr for r in rows]))}
            log(f"  {gen} {A}x{B}: flagged {sim[key]['flagged_by_rule']:.2f}, "
                f"top={cnt.most_common(2)}")
    return sim


def _clustered_dropout(folds_for_dropout: Sequence[DropoutFold], groups: ReferenceGroups,
                       temper: float, thr: float, group_threshold: float,
                       baseline: float | None) -> ClusteredDropout:
    """Aggregate successful held-out repetitions on each dropout grid cell."""
    gmap, gnames = groups.mapping, groups.names
    report: ClusteredDropout = {"fractions": list(DROPOUT_FRACTIONS),
                                "repetitions": DROPOUT_REPS,
                                "baseline_top1_placed": baseline, "schemes": {}}
    for scheme in DROPOUT_SCHEMES:
        cells: list[DropoutCell] = []
        for frac in DROPOUT_FRACTIONS:
            tops: list[float] = []
            placed: list[float] = []
            realised: list[float] = []
            for rep_i in range(DROPOUT_REPS):
                cell, rf = dropout_cell(scheme, frac, rep_i, folds_for_dropout,
                                        temper=temper, admix_threshold=thr,
                                        group_threshold=group_threshold, gmap=gmap,
                                        group_ids=gnames)
                realised.append(rf)
                o = cell["overall"]
                if o["n_placed"]:
                    top1 = o["top1_placed"]
                    assert top1 is not None  # The same row reports at least one placement.
                    tops.append(top1)
                    placed.append(o["n_placed"] / o["n"])
            mean_top1 = float(np.mean(tops)) if tops else None
            cells.append({
                "fraction": frac,
                "realised_fraction": float(np.mean(realised)),
                "top1_placed": mean_top1,
                "placed_fraction": float(np.mean(placed)) if placed else None,
                "delta_top1_placed": (None if mean_top1 is None
                                      or baseline is None
                                      else mean_top1 - baseline),
                "n_repetitions": len(tops)})
            log(f"  dropout {scheme} f={frac:.2f}: top1_placed {mean_top1} "
                f"(realised {cells[-1]['realised_fraction']:.3f})")
        report["schemes"][scheme] = cells
    return report


def _leave_one_out(data: StudySamples, fold: IntArray, store: Sequence[TrainedFold],
                   main_n: int, temper: float, thr: float) -> dict[str, GapResult]:
    """Measure each missing reference population using the remaining population frequencies."""
    dos, pops, pops_list = data.dos, data.pops, data.pops_list
    lopo: dict[str, GapResult] = {}
    for p in pops_list:
        keep_k = [i for i, q in enumerate(pops_list) if q != p]
        te = np.flatnonzero(pops == p)
        rows_top, rows_post, rows_marg = [], [], []
        for f in range(NFOLD):
            sub = te[fold[te] == f]
            if not len(sub):
                continue
            mk = store[f].markers[main_n]
            fsub = store[f].f[keep_k][:, mk]
            G = dos[sub][:, mk].astype(np.float64)
            ll = loglik(G, fsub)
            single = ll.max(axis=1)
            KK = len(keep_k)
            prs = [(i, j) for i in range(KK) for j in range(i + 1, KK)]
            fm = np.stack([(fsub[i] + fsub[j]) / 2 for i, j in prs])
            mm = (loglik(G, fm).max(axis=1) - single) / len(mk)
            P = posterior(ll, temper)
            for q in range(len(sub)):
                rows_top.append(pops_list[keep_k[int(ll[q].argmax())]])
                rows_post.append(float(P[q].max()))
                rows_marg.append(float(mm[q]))
        lopo[p] = {"n": len(rows_top),
                   "nearest_calls": Counter(rows_top).most_common(4),
                   "median_posterior": float(np.median(rows_post)),
                   "flagged_by_rule": float(np.mean(np.array(rows_marg) > thr))}
    return lopo


def _benchmark_scoring(data: StudySamples, store: Sequence[TrainedFold],
                       marker_counts: Sequence[int]) -> dict[str, dict[str, float]]:
    """Time the single-population and mixture likelihood implementations."""
    dos, K = data.dos, len(data.pops_list)
    result: dict[str, dict[str, float]] = {}
    for nm in marker_counts:
        mk = store[0].markers[nm]
        fpop = store[0].f[:, mk]
        gl = dos[0][mk].tolist()
        lf = [[math.log(max(x, EPS)) for x in row] for row in fpop]
        l1 = [[math.log(max(1 - x, EPS)) for x in row] for row in fpop]
        t1 = time.time()
        tot = []
        for k in range(K):
            a, b = lf[k], l1[k]
            tot.append(sum(g * a[i] + (2 - g) * b[i] for i, g in enumerate(gl)))
        t_single = time.time() - t1
        topk = sorted(range(K), key=lambda k: -tot[k])[:6]
        t1 = time.time()
        best = -1e18
        for ai, i in enumerate(topk):
            for j in topk[ai + 1:]:
                s = 0.0
                ai_, aj_ = lf[i], lf[j]
                for m, g in enumerate(gl):
                    fx = (math.exp(ai_[m]) + math.exp(aj_[m])) / 2
                    s += g * math.log(fx) + (2 - g) * math.log1p(-fx)
                best = max(best, s)
        t_mix = time.time() - t1
        t1 = time.time()
        for _ in range(5):
            _ = loglik(dos[0:1][:, mk].astype(np.float64), fpop)
        t_np = (time.time() - t1) / 5
        result[str(nm)] = {
            "n_markers": int(len(mk)),
            "pure_python_single_pop_s": t_single,
            "pure_python_top6_mixture_s": t_mix,
            "pure_python_total_s": t_single + t_mix,
            "numpy_single_pop_s": t_np}
        log(f"  runtime n={len(mk)}: pure python {t_single:.3f}s single + "
            f"{t_mix:.3f}s mixture; numpy {t_np*1000:.1f}ms single")
    return result


def main(*, work: Path = ".", out: Path = "results.json",
         chroms: Sequence[str | int] = ("20", "21", "22"),
         markers: int = DEFAULT_MAIN_N, sample_panel: Path | None = None,
         group_threshold: float = GROUP_THRESHOLD) -> None:
    t0 = time.time()
    stage_seconds = {}
    chrom_ids = [str(c) for c in chroms]
    main_n = int(markers)
    marker_counts = [main_n]
    if sample_panel is None:
        raise ValueError("a --sample-panel path is required: the study no longer reads "
                         "{work}/panel.tsv")

    data = _load_study(work, chrom_ids, sample_panel)
    N, M = data.dos.shape
    log(f"loaded {N} samples x {M} pool markers ({time.time()-t0:.0f}s)")
    stage_seconds["load"] = time.time() - t0

    meta: StudyMetadata = {
        "n_samples": int(N), "n_pool_markers": int(M),
        "chroms": chrom_ids, "pops": data.pops_list, "sup_of_pop": data.sup_of_pop,
        "pop_counts": {p: int((data.pops == p).sum()) for p in data.pops_list},
        "r2_max": R2_MAX, "maf_min": MAF_MIN, "smooth": SMOOTH,
        "nfold": NFOLD, "main_n": main_n, "marker_counts": list(marker_counts),
        "group_threshold": group_threshold,
    }

    fold = _stratified_folds(data.pop_idx, len(data.pops_list))
    meta["fold_sizes"] = [int((fold == f).sum()) for f in range(NFOLD)]
    store = _train_folds(data, fold, marker_counts)
    meta["n_maf_pass"] = [row.n_maf for row in store]
    meta["n_after_prune"] = [row.n_pruned for row in store]

    preds, curve = _held_out_predictions(data, fold, store, marker_counts)
    LL = preds[main_n]
    top = LL.argmax(axis=1)
    chosen_groups, partition = _partition_confusion(data, top)
    Pt, Ts, calibration = _calibrate(LL, data.pop_idx, fold)
    groups, group_report = _group_comparison(data, Pt, chosen_groups)
    # Keep the draws in the same order as fold assignment, missingness and admixture.
    pool_depth = _pool_depth(data, fold, store, groups, chrom_ids)
    missingness = _missingness(data, fold, store, groups, main_n)
    margins_per_marker, thr, margin_report = _margin_calibration(data, fold, store, main_n)
    temper = float(np.mean(Ts))
    simulation = _simulate_admixture(data, fold, store, groups, main_n, temper, thr)

    t1 = time.time()
    posts_all = group_posterior_rows(Pt, groups.mapping, groups.names)
    truth_all = [groups.names[i] for i in groups.truth]
    shipped = shipped_rule(posts_all, margins_per_marker.tolist(), truth_all, thr, group_threshold)
    sr_all = shipped["overall"]
    stage_seconds["shipped_rule"] = time.time() - t1
    log(f"shipped rule: {sr_all['n_placed']} placed of {sr_all['n']} "
        f"({sr_all['n_flagged']} flagged, {sr_all['n_flagged_reported']} of them "
        f"answered as {AMERICAS_GROUP}, {sr_all['n_not_placed']} not placed), "
        f"top1 when placed {sr_all['top1_placed']}")

    t1 = time.time()
    folds_for_dropout = dropout_folds(data.dos, data.pos, data.chrom, fold, store, main_n,
                                      data.pop_idx, groups.mapping, groups.names)
    dropout = _clustered_dropout(folds_for_dropout, groups, temper, thr, group_threshold,
                                 sr_all["top1_placed"])
    stage_seconds["clustered_dropout"] = time.time() - t1
    leave_one_out = _leave_one_out(data, fold, store, main_n, temper, thr)
    runtime = _benchmark_scoring(data, store, marker_counts)

    res: dict[str, object] = {
        "meta": meta, "marker_curve": curve, **_population_confusions(data, top),
        **partition, **calibration, **group_report, "pool_depth": pool_depth,
        "missingness": missingness, **margin_report, "admix_sim": simulation,
        "shipped_rule": shipped, "clustered_dropout": dropout,
        "leave_one_pop_out": leave_one_out, "runtime": runtime,
    }
    stage_seconds["total"] = time.time() - t0
    meta["total_runtime_s"] = time.time() - t0
    meta["stage_seconds"] = stage_seconds
    meta["peak_rss_mb"] = peak_rss_mb()
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True, default=str)
    log(f"wrote {out} in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    # `build_finer_ancestry.py measure` calls main() directly; this is for a hand run on an
    # already-extracted work directory.
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", default=".")
    ap.add_argument("--out", default="results.json")
    ap.add_argument("--chroms", default="20,21,22")
    ap.add_argument("--markers", type=int, default=DEFAULT_MAIN_N)
    ap.add_argument("--sample-panel", required=True)
    a = ap.parse_args()
    main(work=a.work, out=a.out, chroms=a.chroms.split(","), markers=a.markers,
         sample_panel=a.sample_panel)
