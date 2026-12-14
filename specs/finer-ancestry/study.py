#!/usr/bin/env python3
"""Finer-ancestry feasibility study on 1000 Genomes phase 3 chr20/21/22.

Everything here is held-out: marker selection, LD pruning, informativeness
ranking and allele-frequency estimation use training folds only.

Outputs a JSON blob of every number quoted in research.md.
"""
import json
import math
import os
import sys
import time
from collections import Counter

import numpy as np

RNG = np.random.default_rng(20130502)
WORK = sys.argv[1] if len(sys.argv) > 1 else "."
OUT = sys.argv[2] if len(sys.argv) > 2 else "results.json"
CHROMS = os.environ.get("CHROMS","20,21,22").split(",")
NFOLD = 5
MARKER_COUNTS = [int(x) for x in
                 os.environ.get("MARKER_COUNTS", "500,2000,5000,20000").split(",")]
MAIN_N = int(os.environ.get("MAIN_N", "5000"))
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
R2_MAX = float(os.environ.get("R2_MAX", "0.1"))   # LD pruning threshold
GROUP_BAR = float(os.environ.get("GROUP_BAR", "0.80"))
LD_WIN, LD_STEP = 100, 50
MAF_MIN = 0.05        # per-fold, on training samples
SMOOTH = 1.0          # Laplace pseudo-count on each allele
EPS = 1e-9

log = lambda *a: print(*a, flush=True)


# ───────────────────────── data ─────────────────────────
def load():
    h0 = np.concatenate([np.load(f"{WORK}/h0.{c}.npy") for c in CHROMS])
    h1 = np.concatenate([np.load(f"{WORK}/h1.{c}.npy") for c in CHROMS])
    pos = np.concatenate([np.load(f"{WORK}/pos.{c}.npy") for c in CHROMS])
    chrom = np.concatenate([np.full(len(np.load(f"{WORK}/pos.{c}.npy")), int(c))
                            for c in CHROMS])
    with open(f"{WORK}/samples.txt") as fh:
        samples = [l.strip() for l in fh if l.strip()]
    panel = {}
    with open(f"{WORK}/panel.tsv") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and f[0]:
                panel[f[0]] = (f[1], f[2])
    pops = np.array([panel[s][0] for s in samples])
    sups = np.array([panel[s][1] for s in samples])
    return h0, h1, pos, chrom, np.array(samples), pops, sups


# ─────────────────── marker selection (train only) ───────────────────
def allele_freqs(dos_train, pop_idx_train, npop):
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


def informativeness(f, weights=None):
    """Rosenberg et al. 2003 In (mutual information between allele and
    population, nats) for biallelic markers, with equal population weights
    unless given."""
    K = f.shape[0]
    w = np.full(K, 1.0 / K) if weights is None else weights / weights.sum()
    fb = w @ f

    def H(p):
        p = np.clip(p, EPS, 1 - EPS)
        return -(p * np.log(p) + (1 - p) * np.log1p(-p))
    return H(fb) - w @ H(f)


def ld_prune(dos, chrom, keep_mask, r2max=R2_MAX, win=LD_WIN, step=LD_STEP):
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


def select_markers(dos_tr, pop_idx_tr, pops_list, sup_of_pop, chrom, n_want,
                   pruned_mask, f_tr):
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
    chosen, seen, ptr = [], set(), [0] * len(rankings)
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
def loglik(G, f):
    """(n, K) log-likelihood of unphased genotype counts under per-population
    binomial. Binomial coefficient dropped (constant in K)."""
    lf = np.log(np.clip(f, EPS, 1 - EPS))
    l1 = np.log(np.clip(1 - f, EPS, 1 - EPS))
    return G @ (lf - l1).T + 2.0 * l1.sum(axis=1)[None, :]


def posterior(ll, T=1.0):
    z = ll * T
    z = z - z.max(axis=1, keepdims=True)
    e = np.exp(z)
    return e / e.sum(axis=1, keepdims=True)


def wilson(k, n, z=1.96):
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


# ─────────────────── main ───────────────────
def main():
    t0 = time.time()
    h0, h1, pos, chrom, samples, pops, sups = load()
    dos = (h0 + h1).T.copy()                     # (N samples, M markers)
    hapA = h0.T.copy()
    hapB = h1.T.copy()
    del h0, h1
    N, M = dos.shape
    log(f"loaded {N} samples x {M} pool markers ({time.time()-t0:.0f}s)")

    pops_list = sorted({str(p) for p in pops})
    K = len(pops_list)
    pop_idx = np.array([pops_list.index(p) for p in pops])
    sup_of_pop = {}
    for p, s in zip(pops, sups):
        sup_of_pop[str(p)] = str(s)
    res = {"meta": {"n_samples": int(N), "n_pool_markers": int(M),
                    "chroms": CHROMS, "pops": pops_list,
                    "sup_of_pop": sup_of_pop,
                    "pop_counts": {p: int((pops == p).sum()) for p in pops_list},
                    "r2_max": R2_MAX, "maf_min": MAF_MIN, "smooth": SMOOTH,
                    "nfold": NFOLD}}

    # stratified folds
    fold = np.zeros(N, dtype=int)
    for k in range(K):
        idx = np.flatnonzero(pop_idx == k)
        idx = RNG.permutation(idx)
        fold[idx] = np.arange(len(idx)) % NFOLD
    res["meta"]["fold_sizes"] = [int((fold == f).sum()) for f in range(NFOLD)]

    # ---- per-fold training: prune + select + frequencies ----
    store = {}
    for f in range(NFOLD):
        tr = fold != f
        dtr = dos[tr]
        ftr_all, ntr = allele_freqs(dtr, pop_idx[tr], K)
        maf = dtr.mean(axis=0) / 2.0
        ok = (maf >= MAF_MIN) & (maf <= 1 - MAF_MIN)
        t1 = time.time()
        pruned = ld_prune(dtr, chrom, ok)
        log(f"fold {f}: {ok.sum()} MAF-pass, {pruned.sum()} after LD prune "
            f"r2<{R2_MAX} ({time.time()-t1:.0f}s)")
        store[f] = {"pruned": pruned, "f": ftr_all, "n": ntr,
                    "n_maf": int(ok.sum()), "n_pruned": int(pruned.sum())}
        for nm in MARKER_COUNTS:
            store[f][nm] = select_markers(dtr, pop_idx[tr], pops_list,
                                          sup_of_pop, chrom, nm, pruned, ftr_all)
    res["meta"]["n_maf_pass"] = [store[f]["n_maf"] for f in range(NFOLD)]
    res["meta"]["n_after_prune"] = [store[f]["n_pruned"] for f in range(NFOLD)]

    # ---- held-out predictions at each marker count ----
    preds = {}          # nm -> (ll array (N,K), filled per fold)
    for nm in MARKER_COUNTS:
        LL = np.zeros((N, K))
        for f in range(NFOLD):
            te = fold == f
            mk = store[f][nm]
            LL[te] = loglik(dos[te][:, mk].astype(np.float64),
                            store[f]["f"][:, mk])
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
        res.setdefault("marker_curve", {})[str(nm)] = {
            "pop26_top1": acc, "pop26_ci": wilson((top == pop_idx).sum(), N),
            "pop26_top2": acc2,
            "superpop_top1": sacc,
            "superpop_ci": wilson(int((sup_pred == sups).sum()), N),
            "within_continent_oracle_top1": okc / N,
            "within_continent_oracle_ci": wilson(okc, N),
            "n_markers_requested": nm,
            "n_markers_used_mean": float(np.mean([len(store[f][nm])
                                                  for f in range(NFOLD)]))}

    LL = preds[MAIN_N]
    top = LL.argmax(axis=1)

    # ---- confusion matrix, 26 pops ----
    conf = np.zeros((K, K), dtype=int)
    for t, p in zip(top, pop_idx):
        conf[p, t] += 1
    res["confusion26"] = {"pops": pops_list, "matrix": conf.tolist()}
    res["per_pop26"] = {}
    for k, p in enumerate(pops_list):
        n = conf[k].sum()
        res["per_pop26"][p] = {
            "n": int(n), "top1": float(conf[k, k] / n),
            "ci": wilson(int(conf[k, k]), int(n)),
            "worst_confusion": sorted(
                [(pops_list[j], int(conf[k, j])) for j in range(K) if j != k],
                key=lambda x: -x[1])[:3]}

    # ---- superpopulation level ----
    sup_pred = np.array([sup_of_pop[pops_list[t]] for t in top])
    sconf = np.zeros((5, 5), dtype=int)
    for tp, p in zip(sup_pred, sups):
        sconf[SUPERPOPS.index(p), SUPERPOPS.index(tp)] += 1
    res["confusion_super"] = {"pops": SUPERPOPS, "matrix": sconf.tolist()}
    res["per_super"] = {s: {"n": int(sconf[i].sum()),
                            "top1": float(sconf[i, i] / sconf[i].sum()),
                            "ci": wilson(int(sconf[i, i]), int(sconf[i].sum()))}
                        for i, s in enumerate(SUPERPOPS)}

    # ---- merged "resolvable groups": agglomerative merge of most confusable ----
    def eval_groups(groups, sub=None):
        gof = {}
        for i, g in enumerate(groups):
            for p in g:
                gof[p] = i
        s = slice(None) if sub is None else sub
        gt = np.array([gof[str(p)] for p in pops[s]])
        pr = np.array([gof[pops_list[t]] for t in top[s]])
        ng = len(groups)
        C = np.zeros((ng, ng), dtype=int)
        for a, b in zip(gt, pr):
            C[a, b] += 1
        per = {}
        for i, g in enumerate(groups):
            n = C[i].sum()
            per["+".join(sorted(g))] = {"n": int(n),
                                        "top1": float(C[i, i] / n) if n else 0.0,
                                        "ci": wilson(int(C[i, i]), int(n))}
        return C, per, float((gt == pr).mean()), gt, pr

    def derive(sub=None):
        """Agglomerative merge driven by the symmetric cross-call rate. Returns
        (merge_log, cuts) where cuts[n] is the n-group partition."""
        groups, mlog, cuts = [[p] for p in pops_list], [], {}
        while True:
            C, per, acc, _, _ = eval_groups(groups, sub)
            cuts[len(groups)] = {
                "groups": [sorted(g) for g in groups], "overall": acc,
                "per_group": per,
                "min_group_top1": min(v["top1"] for v in per.values())}
            if len(groups) <= 2:
                break
            rows = C.sum(axis=1)
            best, bp = -1, None
            for i in range(len(groups)):
                for j in range(i + 1, len(groups)):
                    x = (C[i, j] + C[j, i]) / max(1, rows[i] + rows[j])
                    if x > best:
                        best, bp = x, (i, j)
            i, j = bp
            mlog.append({"n_groups_before": len(groups), "acc_before": acc,
                         "merged": [sorted(groups[i]), sorted(groups[j])],
                         "cross_call_rate": float(best)})
            groups = [g for q, g in enumerate(groups) if q not in (i, j)] + \
                     [groups[i] + groups[j]]
        return mlog, cuts

    merge_log, cuts = derive()
    res["merge_log"] = merge_log
    res["cuts"] = {str(k): v for k, v in cuts.items()}
    elig = [k for k, v in cuts.items() if v["min_group_top1"] >= GROUP_BAR]
    chosen_ng = max(elig) if elig else 2
    res["group_bar"] = GROUP_BAR
    res["chosen_cut"] = chosen_ng
    chosen_groups = [list(g) for g in cuts[chosen_ng]["groups"]]
    Cc, perc, accc, gt_c, pr_c = eval_groups(chosen_groups)
    res["confusion_groups"] = {"groups": ["+".join(sorted(g)) for g in chosen_groups],
                               "matrix": Cc.tolist(), "overall": accc,
                               "per_group": perc}

    # candidate partitions, each scored on the same held-out predictions.
    # snp2pop10 is published (PMID 32179800, Suppl. Table S3) and so is not
    # fitted to this data at all; refined12 keeps every split that either
    # snp2pop10 or our own confusion supports; derived is ours.
    CANDIDATES = {
        "snp2pop10": [["ACB", "ASW", "ESN", "YRI"], ["GWD", "MSL"], ["LWK"],
                      ["BEB", "GIH", "ITU", "PJL", "STU"],
                      ["CDX", "CHB", "CHS", "KHV"], ["JPT"], ["CEU", "GBR"],
                      ["IBS", "TSI"], ["FIN"], ["CLM", "MXL", "PEL", "PUR"]],
        "refined12": [["ACB", "ASW", "ESN", "YRI"], ["GWD"], ["MSL"], ["LWK"],
                      ["BEB", "GIH", "ITU", "PJL", "STU"],
                      ["CDX", "KHV"], ["CHB", "CHS"], ["JPT"], ["CEU", "GBR"],
                      ["IBS", "TSI"], ["FIN"], ["CLM", "MXL", "PEL", "PUR"]],
        # refined13 = refined12 with South Asia split in two along the real
        # north/south axis; BEB stays with GIH+PJL because a singleton group is
        # penalised by the group-posterior sum.
        "refined13": [["ACB", "ASW", "ESN", "YRI"], ["GWD"], ["MSL"], ["LWK"],
                      ["BEB", "GIH", "PJL"], ["ITU", "STU"],
                      ["CDX", "KHV"], ["CHB", "CHS"], ["JPT"], ["CEU", "GBR"],
                      ["IBS", "TSI"], ["FIN"], ["CLM", "MXL", "PEL", "PUR"]],
        # refined14_ea = refined13 with CDX split from KHV. The East Asian block
        # was identical in all five fold-stability runs, and both score >=94%
        # when mapped from the 26-pop call -- but both become SINGLETON groups,
        # and the one singleton measured so far (BEB in refined14) lost 8.2
        # points under the group-posterior sum. This partition exists to settle
        # that question under the shipped calling rule.
        "refined14_ea": [["ACB", "ASW", "ESN", "YRI"], ["GWD"], ["MSL"], ["LWK"],
                         ["BEB", "GIH", "PJL"], ["ITU", "STU"],
                         ["CDX"], ["KHV"], ["CHB", "CHS"], ["JPT"],
                         ["CEU", "GBR"], ["IBS", "TSI"], ["FIN"],
                         ["CLM", "MXL", "PEL", "PUR"]],
        # refined14 = refined12 with South Asia split three ways (Bengali /
        # north-west / south), the one extra split our confusion supports at
        # >92% per group and that the fold-stability check never breaks.
        "refined14": [["ACB", "ASW", "ESN", "YRI"], ["GWD"], ["MSL"], ["LWK"],
                      ["BEB"], ["GIH", "PJL"], ["ITU", "STU"],
                      ["CDX", "KHV"], ["CHB", "CHS"], ["JPT"], ["CEU", "GBR"],
                      ["IBS", "TSI"], ["FIN"], ["CLM", "MXL", "PEL", "PUR"]],
        "superpop5": [[p for p in pops_list if sup_of_pop[p] == s]
                      for s in SUPERPOPS],
        "derived": chosen_groups,
    }
    res["candidate_partitions"] = {}
    for name, gs in CANDIDATES.items():
        Cs, pers, accs, _, _ = eval_groups([list(g) for g in gs])
        res["candidate_partitions"][name] = {
            "n_groups": len(gs),
            "groups": ["+".join(sorted(g)) for g in gs],
            "matrix": Cs.tolist(), "overall": accs,
            "overall_ci": wilson(int(round(accs * N)), N), "per_group": pers,
            "min_group_top1": min(v["top1"] for v in pers.values())}
        log(f"  partition {name} ({len(gs)} groups): overall {accs:.4f} "
            f"min group {min(v['top1'] for v in pers.values()):.3f}")

    # which partition the rest of the study (calibration, missingness, admixture,
    # the shipped thresholds) is reported for
    SHIP = os.environ.get("SHIP_PARTITION", "derived")
    derived_groups = [list(g) for g in chosen_groups]   # for the stability check
    chosen_groups = [list(g) for g in CANDIDATES[SHIP]]
    res["ship_partition"] = SHIP
    Cc, perc, accc, gt_c, pr_c = eval_groups(chosen_groups)
    res["confusion_groups"] = {"groups": ["+".join(sorted(g)) for g in chosen_groups],
                               "matrix": Cc.tolist(), "overall": accc,
                               "per_group": perc}
    log(f"reporting downstream results for partition {SHIP} "
        f"({len(chosen_groups)} groups, overall {accc:.4f})")

    # accuracy of each candidate partition as a function of marker count
    res["partition_marker_curve"] = {}
    for nm in MARKER_COUNTS:
        topn = preds[nm].argmax(axis=1)
        for name, gs in CANDIDATES.items():
            gof = {p: i for i, g in enumerate(gs) for p in g}
            gt = np.array([gof[str(p)] for p in pops])
            pr = np.array([gof[pops_list[t]] for t in topn])
            k = int((gt == pr).sum())
            res["partition_marker_curve"].setdefault(name, {})[str(nm)] = {
                "overall": k / N, "ci": wilson(k, N)}

    # stability: re-derive the partition leaving one fold's predictions out
    stab = []
    for f in range(NFOLD):
        _, c2 = derive(sub=np.flatnonzero(fold != f))
        same = (sorted(tuple(sorted(g)) for g in c2[chosen_ng]["groups"]) ==
                sorted(tuple(sorted(g)) for g in derived_groups))
        stab.append({"fold_left_out": f, "identical_partition": bool(same),
                     "groups": [sorted(g) for g in c2[chosen_ng]["groups"]]})
    res["group_stability_leave_one_fold_out"] = stab
    log("group partition identical when each fold is left out of the "
        f"derivation: {[s['identical_partition'] for s in stab]}")
    log(f"chosen group cut: {chosen_ng} groups, overall {accc:.4f}")

    # ---- calibration of the 26-pop posterior, and tempering ----
    def ece(p_max, correct, nbins=10):
        bins = np.clip((p_max * nbins).astype(int), 0, nbins - 1)
        rows, tot = [], 0.0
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

    correct26 = (top == pop_idx).astype(float)
    P1 = posterior(LL, 1.0)
    rows, e1 = ece(P1.max(axis=1), correct26)
    res["calibration_T1"] = {"bins": rows, "ece": e1,
                             "mean_confidence": float(P1.max(axis=1).mean()),
                             "accuracy": float(correct26.mean())}

    # tempering fitted out-of-fold: T for fold f fitted on the other folds
    def fit_T(ll, truth):
        best, bT = 1e18, 1.0
        for T in np.exp(np.linspace(math.log(1e-5), math.log(1.0), 160)):
            p = posterior(ll, T)
            nll = -np.log(np.clip(p[np.arange(len(truth)), truth], 1e-12, 1)).mean()
            if nll < best:
                best, bT = nll, T
        return float(bT)

    Ts, Pt = [], np.zeros_like(P1)
    for f in range(NFOLD):
        other = fold != f
        T = fit_T(LL[other], pop_idx[other])
        Ts.append(T)
        Pt[fold == f] = posterior(LL[fold == f], T)
    rows, e2 = ece(Pt.max(axis=1), correct26)
    res["calibration_tempered"] = {"T_per_fold": Ts, "T_mean": float(np.mean(Ts)),
                                   "bins": rows, "ece": e2,
                                   "mean_confidence": float(Pt.max(axis=1).mean())}
    log(f"ECE 26-pop: raw {e1:.3f} -> tempered {e2:.3f} (T~{np.mean(Ts):.4f})")

    # group-level posterior (sum within group) + calibration + threshold rule
    gmap = np.zeros(K, dtype=int)
    for i, g in enumerate(chosen_groups):
        for p in g:
            gmap[pops_list.index(p)] = i
    NG = len(chosen_groups)
    def group_post(P):
        Q = np.zeros((len(P), NG))
        for i in range(NG):
            Q[:, i] = P[:, gmap == i].sum(axis=1)
        return Q
    Qt = group_post(Pt)
    gtop = Qt.argmax(axis=1)
    gtruth = np.array([gmap[pop_idx[i]] for i in range(N)])
    correctg = (gtop == gtruth).astype(float)
    rows, eg = ece(Qt.max(axis=1), correctg)
    res["calibration_groups_tempered"] = {"bins": rows, "ece": eg,
                                          "accuracy": float(correctg.mean()),
                                          "mean_confidence": float(Qt.max(axis=1).mean())}
    # the confusion the shipped rule would actually produce: argmax of the
    # summed group posterior (not the 26-pop argmax mapped up)
    gnames = ["+".join(sorted(g)) for g in chosen_groups]
    Cg = np.zeros((NG, NG), dtype=int)
    for a, b in zip(gtruth, gtop):
        Cg[a, b] += 1
    res["confusion_groups_posterior"] = {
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
    res["abstention"] = []
    for thr in [0.0, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95]:
        s = Qt.max(axis=1) >= thr
        res["abstention"].append({
            "threshold": thr, "coverage": float(s.mean()),
            "accuracy_when_reported": float(correctg[s].mean()) if s.any() else None,
            "ci": wilson(int(correctg[s].sum()), int(s.sum())) if s.any() else None})

    # ---- pool depth: does a deeper candidate pool help at fixed marker count? ----
    res["pool_depth"] = {}
    for sub in (["22"], ["21", "22"], ["20", "21", "22"]):
        subset = np.isin(chrom, [int(c) for c in sub])
        if not subset.any() or sorted(sub) != sorted(set(sub) & set(CHROMS)):
            continue
        for nm in (500, 2000):
            LLp = np.zeros((N, K))
            nused, pool = [], []
            for f in range(NFOLD):
                te = fold == f
                pr = store[f]["pruned"] & subset
                pool.append(int(pr.sum()))
                mk = select_markers(dos[fold != f], pop_idx[fold != f], pops_list,
                                    sup_of_pop, chrom, nm, pr, store[f]["f"])
                nused.append(len(mk))
                LLp[te] = loglik(dos[te][:, mk].astype(np.float64),
                                 store[f]["f"][:, mk])
            t = LLp.argmax(axis=1)
            res["pool_depth"][f"chr{'+'.join(sub)}_n{nm}"] = {
                "pruned_pool_mean": float(np.mean(pool)),
                "n_markers_mean": float(np.mean(nused)),
                "pop26_top1": float((t == pop_idx).mean()),
                "group_top1": float((gmap[t] == gtruth).mean())}
            log(f"  pool chr{'+'.join(sub)} (pruned {np.mean(pool):.0f}) n={nm}: "
                f"26-pop {(t == pop_idx).mean():.4f} "
                f"group {(gmap[t] == gtruth).mean():.4f}")

    # ---- the panel that would ship: selection + frequencies on all 2504 ----
    f_all, n_all = allele_freqs(dos, pop_idx, K)
    maf_all = dos.mean(axis=0) / 2
    ok_all = (maf_all >= MAF_MIN) & (maf_all <= 1 - MAF_MIN)
    pruned_all = ld_prune(dos, chrom, ok_all)
    res["ship_panel"] = {"pruned_pool_all_samples": int(pruned_all.sum())}
    alleles = {}
    for c in CHROMS:
        with open(f"{WORK}/alleles.{c}.tsv") as fh:
            for line in fh:
                ch, p, ref, alt, af = line.split("\t")
                alleles[(int(ch), int(p))] = (ref, alt)
    for nm in MARKER_COUNTS:
        mk = select_markers(dos, pop_idx, pops_list, sup_of_pop, chrom, nm,
                            pruned_all, f_all)
        rows = []
        for m in mk:
            ref, alt = alleles[(int(chrom[m]), int(pos[m]))]
            rows.append([int(chrom[m]), int(pos[m]), ref, alt,
                         [round(float(f_all[k, m]), 4) for k in range(K)]])
        path = f"{WORK}/panel_{nm}.json"
        with open(path, "w") as fh:
            json.dump({"populations": pops_list, "markers": rows}, fh,
                      separators=(",", ":"))
        os.system(f"gzip -9 -f -k {path}")
        res["ship_panel"][str(nm)] = {
            "n_markers": int(len(mk)),
            "json_bytes": os.path.getsize(path),
            "json_gz_bytes": os.path.getsize(path + ".gz")}
        log(f"  ship panel n={len(mk)}: {os.path.getsize(path)/1e6:.2f} MB json, "
            f"{os.path.getsize(path+'.gz')/1e6:.2f} MB gz")

    # ---- missingness ----
    res["missingness"] = {}
    for rate in [0.0, 0.02, 0.05, 0.10]:
        ok26 = ok_g = 0
        for f in range(NFOLD):
            te = np.flatnonzero(fold == f)
            mk = store[f][MAIN_N]
            G = dos[te][:, mk].astype(np.float64)
            if rate > 0:
                drop = RNG.random(G.shape) < rate
                G = np.where(drop, 0.0, G)
            ll = loglik(G, store[f]["f"][:, mk])
            t = ll.argmax(axis=1)
            ok26 += int((t == pop_idx[te]).sum())
            ok_g += int((gmap[t] == gtruth[te]).sum())
        gcall = np.zeros(NG, dtype=int)
        for f in range(NFOLD):
            te = np.flatnonzero(fold == f)
            mk = store[f][MAIN_N]
            G = dos[te][:, mk].astype(np.float64)
            if rate > 0:
                G = np.where(RNG.random(G.shape) < rate, 0.0, G)
            for t in loglik(G, store[f]["f"][:, mk]).argmax(axis=1):
                gcall[gmap[t]] += 1
        res["missingness"][f"{rate:.2f}"] = {
            "pop26_top1": ok26 / N, "pop26_ci": wilson(ok26, N),
            "group_top1": ok_g / N, "group_ci": wilson(ok_g, N),
            "group_call_share": {gnames[i]: round(float(gcall[i] / N), 4)
                                 for i in range(NG)}}
        log(f"  missing {rate:.0%}: 26-pop {ok26/N:.4f}  group {ok_g/N:.4f}")

    # ---- outside/between-reference rule ----
    # margin = best 50/50 two-population mixture logL - best single-pop logL
    def margins(G, fpop, topn=None):
        """best 50/50 two-population mixture logL - best single-population logL.
        With topn, only pairs among that sample's topn single populations are
        searched (what a <2 s pure-Python tool can afford)."""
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

    marg_pure = np.zeros(N)
    marg_top6 = np.zeros(N)
    for f in range(NFOLD):
        te = np.flatnonzero(fold == f)
        mk = store[f][MAIN_N]
        G = dos[te][:, mk].astype(np.float64)
        marg_pure[te], _ = margins(G, store[f]["f"][:, mk])
        marg_top6[te], _ = margins(G, store[f]["f"][:, mk], topn=6)
    nmk = float(np.mean([len(store[f][MAIN_N]) for f in range(NFOLD)]))
    res["admix_margin_top6_vs_full"] = {
        "max_abs_diff_per_marker": float(np.abs(marg_pure - marg_top6).max() / nmk),
        "frac_identical": float(np.isclose(marg_pure, marg_top6).mean()),
        "pearson_r": float(np.corrcoef(marg_pure, marg_top6)[0, 1])}
    # does the cheaper search ever change the flag? (threshold set below on the
    # full search, so compare decisions at that same threshold)
    _thr0 = float(np.quantile(
        marg_pure[(sups != "AMR") & ~np.isin(pops, ["ASW", "ACB"])] / nmk, 0.95))
    res["admix_margin_top6_vs_full"]["flag_disagreement_rate"] = float(
        ((marg_pure / nmk > _thr0) != (marg_top6 / nmk > _thr0)).mean())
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

    # ---- simulated first-generation admixture (held-out parents) ----
    def recombine(hA, hB, p, c):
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

    sim = {}
    pairs_to_try = [("CEU", "CHB"), ("CEU", "YRI"), ("YRI", "CHB"),
                    ("CEU", "GIH"), ("FIN", "TSI"), ("CEU", "GBR"),
                    ("CHB", "JPT"), ("GIH", "PJL"), ("YRI", "LWK"),
                    ("TSI", "GIH"), ("CEU", "TSI"), ("IBS", "YRI")]
    for A, B in pairs_to_try:
        for gen, frac in (("F1", 0.5), ("backcross", 0.25)):
            rows = []
            for f in range(NFOLD):
                te = np.flatnonzero(fold == f)
                mk = store[f][MAIN_N]
                mp, mc = pos[mk], chrom[mk]
                fa = [i for i in te if str(pops[i]) == A]
                fb = [i for i in te if str(pops[i]) == B]
                n = min(len(fa), len(fb))
                if n == 0:
                    continue
                G = []
                for i in range(n):
                    ga = recombine(hapA[fa[i]][mk].astype(np.int8),
                                   hapB[fa[i]][mk].astype(np.int8), mp, mc)
                    gb = recombine(hapA[fb[i]][mk].astype(np.int8),
                                   hapB[fb[i]][mk].astype(np.int8), mp, mc)
                    if frac == 0.5:
                        G.append(ga + gb)
                    else:               # F1(ga,gb) crossed back to a pure A
                        j = fa[(i + 1) % n]
                        g2 = recombine(hapA[j][mk].astype(np.int8),
                                       hapB[j][mk].astype(np.int8), mp, mc)
                        G.append(recombine(ga, gb, mp, mc) + g2)
                G = np.stack(G).astype(np.float64)
                m, lls = margins(G, store[f]["f"][:, mk])
                P = posterior(lls, float(np.mean(Ts)))
                t = lls.argmax(axis=1)
                for i in range(n):
                    rows.append({"top": pops_list[t[i]],
                                 "top_group": "+".join(sorted(chosen_groups[gmap[t[i]]])),
                                 "post": float(P[i].max()),
                                 "margin_per_marker": float(m[i] / len(mk))})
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
                                                  for r in rows]))}
            log(f"  {gen} {A}x{B}: flagged {sim[key]['flagged_by_rule']:.2f}, "
                f"top={cnt.most_common(2)}")
    res["admix_sim"] = sim

    # ---- leave-one-population-out: a population the reference lacks ----
    lopo = {}
    for p in pops_list:
        keep_k = [i for i, q in enumerate(pops_list) if q != p]
        te = np.flatnonzero(pops == p)
        rows_top, rows_post, rows_marg = [], [], []
        for f in range(NFOLD):
            sub = te[fold[te] == f]
            if not len(sub):
                continue
            mk = store[f][MAIN_N]
            fsub = store[f]["f"][keep_k][:, mk]
            G = dos[sub][:, mk].astype(np.float64)
            ll = loglik(G, fsub)
            single = ll.max(axis=1)
            KK = len(keep_k)
            prs = [(i, j) for i in range(KK) for j in range(i + 1, KK)]
            fm = np.stack([(fsub[i] + fsub[j]) / 2 for i, j in prs])
            mm = (loglik(G, fm).max(axis=1) - single) / len(mk)
            P = posterior(ll, np.mean(Ts))
            for q in range(len(sub)):
                rows_top.append(pops_list[keep_k[int(ll[q].argmax())]])
                rows_post.append(float(P[q].max()))
                rows_marg.append(float(mm[q]))
        lopo[p] = {"n": len(rows_top),
                   "nearest_calls": Counter(rows_top).most_common(4),
                   "median_posterior": float(np.median(rows_post)),
                   "flagged_by_rule": float(np.mean(np.array(rows_marg) > thr))}
    res["leave_one_pop_out"] = lopo

    # ---- runtime: pure Python vs numpy, at each marker count ----
    res["runtime"] = {}
    for nm in MARKER_COUNTS:
        mk = store[0][nm]
        fpop = store[0]["f"][:, mk]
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
        res["runtime"][str(nm)] = {
            "n_markers": int(len(mk)),
            "pure_python_single_pop_s": t_single,
            "pure_python_top6_mixture_s": t_mix,
            "pure_python_total_s": t_single + t_mix,
            "numpy_single_pop_s": t_np}
        log(f"  runtime n={len(mk)}: pure python {t_single:.3f}s single + "
            f"{t_mix:.3f}s mixture; numpy {t_np*1000:.1f}ms single")

    res["meta"]["total_runtime_s"] = time.time() - t0
    with open(OUT, "w") as fh:
        json.dump(res, fh, indent=1, sort_keys=True, default=str)
    log(f"wrote {OUT} in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
