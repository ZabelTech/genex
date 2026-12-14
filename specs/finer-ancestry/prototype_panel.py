#!/usr/bin/env python3
"""Prototype for `lineage().finer_ancestry`: build a 26-population allele-frequency
panel from 1000 Genomes phase 3, and score one genoscope genome against it.

This is research code for specs/finer-ancestry/research.md, not shipped code. It
contains the exact method whose held-out accuracy is reported there.

Subcommands
  extract   one chromosome of a 1000G genotype VCF -> phased haplotype matrices
            (needs bcftools + tabix on PATH; writes h0/h1/pos/alleles to --work)
  build     the extracted matrices -> finer_ancestry_panel.json (all 2504 samples)
  score     a genome SQLite (genoscope `variants` table) + a panel -> the call
  selftest  score a synthetic ALT-copy vector, so the scorer can be exercised
            without any real person's genome

Scoring is pure Python + sqlite3; numpy is needed only by `extract` and `build`.

Example
  python prototype_panel.py extract --chrom 22 \
      --vcf ALL.chr22.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz \
      --mask 20140520.strict_mask.autosomes.bed.gz --work work/
  python prototype_panel.py build --work work/ --markers 20000 \
      --out mcp_server/finer_ancestry_panel.json
  python prototype_panel.py score --panel mcp_server/finer_ancestry_panel.json \
      --genome uploads/<job>/result.sqlite
"""
import argparse
import json
import math
import os
import re
import sqlite3
import subprocess
import sys

EPS = 1e-9
SUPERPOPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
MAF_MIN = 0.05          # on the reference samples
R2_MAX = 0.1            # LD pruning threshold (sliding 100-marker window, step 50)
LD_WIN, LD_STEP = 100, 50
SMOOTH = 1.0            # Laplace pseudo-count per allele
MIN_MARKERS_SCORED = 0.80   # refuse below this fraction of the panel usable
MIX_TOPN = 6            # mixture search is restricted to the 6 best single pops

# The recommended partition and thresholds (research.md §5.4, §5.5, §5.7, J2-J5).
# `temper`, `group_threshold` and `admix_margin_threshold` are MEASURED on the
# 5-chromosome, 20,000-marker panel this study built; a genome-wide rebuild must
# re-measure all three (research.md §6.3).
DEFAULT_CONFIG = {
    "groups": [
        ["CEU", "GBR"], ["IBS", "TSI"], ["FIN"],
        ["CHB", "CHS"], ["CDX", "KHV"], ["JPT"],
        ["BEB", "GIH", "PJL"], ["ITU", "STU"],
        ["ACB", "ASW", "ESN", "YRI"], ["GWD"], ["MSL"], ["LWK"],
        ["CLM", "MXL", "PEL", "PUR"],
    ],
    # Labels are the 1000 Genomes project's own sampling descriptions, never a
    # demonym on its own and never a nationality (research.md §8.3).
    "group_labels": {
        "CEU+GBR": "the reference samples collected in England and Scotland, and "
                   "from Utah residents of northern and western European ancestry",
        "IBS+TSI": "the reference samples collected in Spain and in Tuscany, Italy",
        "FIN": "the reference samples collected in Finland",
        "CHB+CHS": "the Han Chinese reference samples collected in Beijing and in "
                   "southern China",
        "CDX+KHV": "the reference samples collected from Dai people in "
                   "Xishuangbanna, China and Kinh people in Ho Chi Minh City, Vietnam",
        "JPT": "the reference samples collected in Tokyo",
        "BEB+GIH+PJL": "the reference samples collected from Bengali people in "
                       "Bangladesh, Punjabi people in Lahore, Pakistan, and "
                       "Gujarati Indians sampled in Houston, Texas",
        "ITU+STU": "the reference samples collected from Indian Telugu people "
                   "sampled in the UK and Sri Lankan Tamil people sampled in the UK",
        "ACB+ASW+ESN+YRI": "the reference samples collected from Yoruba and Esan "
                           "people in Nigeria, and from people of African ancestry "
                           "in Barbados and the southwestern United States",
        "GWD": "the reference samples collected from Gambian people in the Western "
               "Division of The Gambia",
        "MSL": "the reference samples collected from Mende people in Sierra Leone",
        "LWK": "the reference samples collected from Luhya people in Webuye, Kenya",
        "CLM+MXL+PEL+PUR": "the reference samples collected in Medellin (Colombia), "
                           "Lima (Peru) and Puerto Rico, and from people of Mexican "
                           "ancestry in Los Angeles",
    },
    "temper": 0.0253,
    "group_threshold": 0.60,
    "admix_margin_threshold": 0.00342,
}


# ───────────────────────────── extract ─────────────────────────────
def cmd_extract(a):
    import numpy as np
    os.makedirs(a.work, exist_ok=True)
    expr = f'TYPE="snp" && N_ALT=1 && AF>={a.afmin} && AF<={1 - a.afmin}'
    # pass 1: sites only (no genotype decode) -> thin to a minimum spacing
    p = subprocess.Popen(
        ["bcftools", "query", "-T", a.mask, "-i", expr,
         "-f", "%POS\t%REF\t%ALT\n", a.vcf],
        stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    cand = [(int(pos), ref, alt) for pos, ref, alt in
            (l.rstrip("\n").split("\t") for l in p.stdout)
            if len(ref) == 1 and len(alt) == 1]
    p.wait()
    if p.returncode:
        sys.exit(f"bcftools pass 1 failed on chr{a.chrom}")
    from collections import Counter
    dup = {q for q, n in Counter(c[0] for c in cand).items() if n > 1}
    kept, last = [], -(10 ** 9)
    for pos, ref, alt in cand:
        if pos not in dup and pos - last >= a.spacing:
            last = pos
            kept.append((pos, ref, alt))
    print(f"chr{a.chrom}: {len(cand)} candidate biallelic SNVs in the strict mask "
          f"with AF>={a.afmin}; {len(dup)} duplicated positions dropped; "
          f"{len(kept)} after {a.spacing}bp thinning", flush=True)

    sel = os.path.join(a.work, f"sites.{a.chrom}.tsv")
    with open(sel, "w") as fh:
        for pos, _, _ in kept:
            fh.write(f"{a.chrom}\t{pos}\n")
    subprocess.run(["bgzip", "-f", sel], check=True)
    subprocess.run(["tabix", "-s1", "-b2", "-e2", "-f", sel + ".gz"], check=True)

    # pass 2: genotypes at the selected sites only
    samples = subprocess.run(["bcftools", "query", "-l", a.vcf],
                             capture_output=True, text=True, check=True).stdout
    nsamp = samples.count("\n")
    with open(os.path.join(a.work, "samples.txt"), "w") as fh:
        fh.write(samples)
    h0 = np.zeros((len(kept), nsamp), dtype=np.uint8)
    h1 = np.zeros((len(kept), nsamp), dtype=np.uint8)
    idx = {(pos, ref, alt): i for i, (pos, ref, alt) in enumerate(kept)}
    p = subprocess.Popen(
        ["bcftools", "query", "-T", sel + ".gz", "-i", expr,
         "-f", "%POS\t%REF\t%ALT[\t%GT]\n", a.vcf],
        stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    seen = 0
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        i = idx.get((int(f[0]), f[1], f[2]))
        if i is None:
            continue
        g = np.frombuffer("".join(f[3:]).encode(), dtype=np.uint8).reshape(nsamp, 3)
        h0[i], h1[i] = g[:, 0] - ord("0"), g[:, 2] - ord("0")
        seen += 1
    p.wait()
    if p.returncode or seen != len(kept):
        sys.exit(f"bcftools pass 2 failed on chr{a.chrom} ({seen}/{len(kept)})")
    if h0.max() > 1 or h1.max() > 1:
        sys.exit("unexpected allele codes (not biallelic?)")
    np.save(os.path.join(a.work, f"h0.{a.chrom}.npy"), h0)
    np.save(os.path.join(a.work, f"h1.{a.chrom}.npy"), h1)
    np.save(os.path.join(a.work, f"pos.{a.chrom}.npy"),
            np.array([k[0] for k in kept], dtype=np.int64))
    with open(os.path.join(a.work, f"alleles.{a.chrom}.tsv"), "w") as fh:
        for pos, ref, alt in kept:
            fh.write(f"{a.chrom}\t{pos}\t{ref}\t{alt}\n")
    print(f"chr{a.chrom}: wrote {len(kept)} markers x {nsamp} samples", flush=True)


# ─────────────────── frequency / informativeness / pruning ───────────────────
def allele_freqs(dos, pop_idx, npop):
    import numpy as np
    alt = np.zeros((npop, dos.shape[1]))
    n = np.zeros(npop)
    for k in range(npop):
        s = pop_idx == k
        n[k] = s.sum()
        alt[k] = dos[s].sum(axis=0)
    return (alt + SMOOTH) / (2 * n[:, None] + 2 * SMOOTH), n


def informativeness(f):
    """Rosenberg et al. 2003 (PMID 14631557) I_n for biallelic markers, in nats,
    with equal population weights."""
    import numpy as np

    def H(p):
        p = np.clip(p, EPS, 1 - EPS)
        return -(p * np.log(p) + (1 - p) * np.log1p(-p))
    return H(f.mean(axis=0)) - H(f).mean(axis=0)


def ld_prune(dos, chrom, keep):
    """Greedy sliding-window r^2 pruning, in the spirit of
    `plink --indep-pairwise 100 50 0.1`."""
    import numpy as np
    keep = keep.copy()
    allidx = np.flatnonzero(keep)
    for c in np.unique(chrom):
        idx = allidx[chrom[allidx] == c]
        g = dos[:, idx].astype(np.float32)
        g -= g.mean(axis=0)
        sd = g.std(axis=0)
        sd[sd == 0] = 1
        g /= sd
        alive = np.ones(len(idx), dtype=bool)
        for start in range(0, max(1, len(idx) - 1), LD_STEP):
            sl = slice(start, min(start + LD_WIN, len(idx)))
            loc = np.flatnonzero(alive[sl]) + start
            if len(loc) < 2:
                continue
            sub = g[:, loc]
            r2 = (sub.T @ sub / g.shape[0]) ** 2
            np.fill_diagonal(r2, 0.0)
            for i in range(len(loc)):
                if alive[loc[i]]:
                    for j in range(i + 1, len(loc)):
                        if alive[loc[j]] and r2[i, j] > R2_MAX:
                            alive[loc[j]] = False
        keep[idx[~alive]] = False
    return keep


def select_markers(pops_list, sup_of_pop, n_want, cand, f):
    """Equal shares from each of the five within-superpopulation I_n rankings plus
    one all-population ranking, deduped in round-robin order."""
    import numpy as np
    rankings = []
    for sp in SUPERPOPS:
        ks = [i for i, p in enumerate(pops_list) if sup_of_pop[p] == sp]
        rankings.append(cand[np.argsort(-informativeness(f[ks][:, cand]))])
    rankings.append(cand[np.argsort(-informativeness(f[:, cand]))])
    chosen, seen, ptr = [], set(), [0] * len(rankings)
    while len(chosen) < n_want:
        moved = False
        for r in range(len(rankings)):
            while ptr[r] < len(rankings[r]):
                m = int(rankings[r][ptr[r]])
                ptr[r] += 1
                if m not in seen:
                    seen.add(m)
                    chosen.append(m)
                    moved = True
                    break
            if len(chosen) >= n_want:
                break
        if not moved:
            break
    return np.array(sorted(chosen))


# ───────────────────────────── build ─────────────────────────────
def cmd_build(a):
    import numpy as np
    chroms = sorted({f.split(".")[1] for f in os.listdir(a.work)
                     if f.startswith("h0.")}, key=int)
    if not chroms:
        sys.exit(f"no extracted matrices in {a.work}")
    h0 = np.concatenate([np.load(f"{a.work}/h0.{c}.npy") for c in chroms])
    h1 = np.concatenate([np.load(f"{a.work}/h1.{c}.npy") for c in chroms])
    pos = np.concatenate([np.load(f"{a.work}/pos.{c}.npy") for c in chroms])
    chrom = np.concatenate([np.full(len(np.load(f"{a.work}/pos.{c}.npy")), int(c))
                            for c in chroms])
    dos = (h0 + h1).T.copy()
    del h0, h1
    with open(f"{a.work}/samples.txt") as fh:
        samples = [l.strip() for l in fh if l.strip()]
    panel = {}
    with open(a.sample_panel) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3 and f[0]:
                panel[f[0]] = (f[1], f[2])
    pops = [panel[s][0] for s in samples]
    pops_list = sorted(set(pops))
    pop_idx = np.array([pops_list.index(p) for p in pops])
    sup_of_pop = {panel[s][0]: panel[s][1] for s in samples}

    freq, _ = allele_freqs(dos, pop_idx, len(pops_list))
    maf = dos.mean(axis=0) / 2
    ok = (maf >= MAF_MIN) & (maf <= 1 - MAF_MIN)
    pruned = ld_prune(dos, chrom, ok)
    print(f"{dos.shape[1]} pool markers; {int(ok.sum())} pass MAF>={MAF_MIN}; "
          f"{int(pruned.sum())} after LD pruning r2<{R2_MAX}", flush=True)
    mk = select_markers(pops_list, sup_of_pop, a.markers,
                        np.flatnonzero(pruned), freq)

    alleles = {}
    for c in chroms:
        with open(f"{a.work}/alleles.{c}.tsv") as fh:
            for line in fh:
                ch, p, ref, alt = line.rstrip("\n").split("\t")[:4]
                alleles[(int(ch), int(p))] = (ref, alt)
    cfg = json.load(open(a.config)) if a.config else dict(DEFAULT_CONFIG)
    missing = [k for k in ("groups", "temper", "group_threshold",
                           "admix_margin_threshold") if cfg.get(k) is None]
    if missing:
        sys.exit(f"config is missing calibrated values: {missing}; a panel without "
                 "them would emit meaningless confidences (research.md 6.3)")
    out = {
        "schema": 1,
        "source": "1000 Genomes phase 3, release 20130502, GRCh37, "
                  "biallelic SNVs inside the 20140520 strict accessibility mask",
        "populations": pops_list,
        "superpopulation_of": sup_of_pop,
        "groups": cfg.get("groups"),
        "group_labels": cfg.get("group_labels"),
        "temper": cfg.get("temper"),
        "group_threshold": cfg.get("group_threshold"),
        "admix_margin_threshold": cfg.get("admix_margin_threshold"),
        "n_reference_samples": len(samples),
        # chrom, pos (GRCh37, 1-based), ref, alt, ALT frequency per population
        "markers": [[int(chrom[m]), int(pos[m]),
                     alleles[(int(chrom[m]), int(pos[m]))][0],
                     alleles[(int(chrom[m]), int(pos[m]))][1],
                     [round(float(freq[k, m]), 4) for k in range(len(pops_list))]]
                    for m in mk],
    }
    with open(a.out, "w") as fh:
        json.dump(out, fh, separators=(",", ":"))
    print(f"wrote {a.out}: {len(mk)} markers, {os.path.getsize(a.out)} bytes",
          flush=True)


# ───────────────────────────── score ─────────────────────────────
def gt_alt_copies(gt, ref, alt, want_ref, want_alt):
    """ALT copies at a panel marker from one genoscope `variants` row, or None if
    the row is a no-call or is not the panel's REF/ALT pair."""
    if ref != want_ref or alt != want_alt or not gt:
        return None
    n = 0
    for i in re.split(r"[/|]", gt.strip()):
        if i in (".", ""):
            return None
        n += 1 if i == "1" else 0
    return n


def read_genome(db, markers):
    """(alt_copies list, n_rows_matched, n_rows_conflicting). A marker with no row
    is 0 ALT copies: genoscope stores only non-reference PASS rows."""
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    by_site = {}
    for i, (c, p, ref, alt, _) in enumerate(markers):
        by_site.setdefault((f"chr{c}", p), []).append((i, ref, alt))
    dos = [0] * len(markers)
    matched, saw_other = set(), set()
    keys = sorted(by_site)
    for s in range(0, len(keys), 450):
        chunk = keys[s:s + 450]
        q = " OR ".join(["(chrom=? AND pos=?)"] * len(chunk))
        args = [x for k in chunk for x in k]
        for r in con.execute(f"SELECT chrom,pos,ref,alt,gt FROM variants "
                             f"WHERE {q}", args):
            for i, ref, alt in by_site.get((r["chrom"], r["pos"]), []):
                n = gt_alt_copies(r["gt"], r["ref"], r["alt"], ref, alt)
                if n is None:
                    saw_other.add(i)
                else:
                    dos[i] = n
                    matched.add(i)
    con.close()
    # A marker is unusable only if the genome has a row at that position and none
    # of those rows is the panel's REF/ALT pair: then "no row" cannot be read as
    # "homozygous reference". Markers with no row at all are usable and score 0.
    unusable = sorted(saw_other - matched)
    return dos, len(matched), unusable


def score(dos, panel):
    """The shipped-side computation: per-population binomial log-likelihood over
    ALT copies, tempered softmax, group posterior, and the mixture-vs-single
    margin that flags people between or outside the reference groups."""
    pops = panel["populations"]
    K, M = len(pops), len(panel["markers"])
    lf = [[0.0] * M for _ in range(K)]
    l1 = [[0.0] * M for _ in range(K)]
    for m, row in enumerate(panel["markers"]):
        for k, f in enumerate(row[4]):
            f = min(max(f, EPS), 1 - EPS)
            lf[k][m] = math.log(f)
            l1[k][m] = math.log1p(-f)
    ll = [sum(g * lf[k][m] + (2 - g) * l1[k][m] for m, g in enumerate(dos))
          for k in range(K)]

    T = panel["temper"]
    mx = max(x * T for x in ll)
    e = [math.exp(x * T - mx) for x in ll]
    z = sum(e)
    post = [x / z for x in e]

    groups = panel["groups"]
    gof = {p: i for i, g in enumerate(groups) for p in g}
    gpost = [0.0] * len(groups)
    for k, p in enumerate(pops):
        gpost[gof[p]] += post[k]
    gi = max(range(len(groups)), key=lambda i: gpost[i])

    # Best equal mixture of two reference populations vs the best single one.
    # Only pairs among the MIX_TOPN best-fitting single populations are searched:
    # research.md §5.6 measures that this is indistinguishable from the full
    # 325-pair search and keeps the tool inside its runtime budget.
    best_single = max(ll)
    top = sorted(range(K), key=lambda k: -ll[k])[:MIX_TOPN]
    best_mix, best_pair = -float("inf"), None
    for ai, i in enumerate(top):
        for j in top[ai + 1:]:
            s = 0.0
            for m, g in enumerate(dos):
                f = (math.exp(lf[i][m]) + math.exp(lf[j][m])) / 2
                f = min(max(f, EPS), 1 - EPS)
                s += g * math.log(f) + (2 - g) * math.log1p(-f)
            if s > best_mix:
                best_mix, best_pair = s, (pops[i], pops[j])
    margin = (best_mix - best_single) / M

    return {
        "group": "+".join(sorted(groups[gi])),
        "group_label": panel["group_labels"]["+".join(sorted(groups[gi]))],
        "group_confidence": round(gpost[gi], 3),
        "group_posteriors": {"+".join(sorted(g)): round(gpost[i], 3)
                             for i, g in enumerate(groups)},
        "nearest_populations": sorted(
            [{"population": p, "score": round(post[k], 3)}
             for k, p in enumerate(pops)],
            key=lambda x: -x["score"])[:3],
        "between_or_outside_reference_groups": margin > panel["admix_margin_threshold"],
        "mixture_margin_per_marker": round(margin, 5),
        "closest_two_population_mixture": list(best_pair),
        "confident": gpost[gi] >= panel["group_threshold"],
        "markers": M,
    }


def cmd_score(a):
    panel = json.load(open(a.panel))
    for k in ("groups", "group_labels", "temper", "group_threshold",
              "admix_margin_threshold"):
        if not panel.get(k):
            sys.exit(f"panel is missing {k} (pass --config to `build`)")
    dos, matched, unusable = read_genome(a.genome, panel["markers"])
    M = len(panel["markers"])
    usable = (M - len(unusable)) / M
    if usable < MIN_MARKERS_SCORED:
        print(json.dumps({"available": False,
                          "reason": f"only {usable:.1%} of the {M} panel markers "
                                    "are usable in this genome",
                          "usable_fraction": round(usable, 4)}, indent=1))
        return
    # markers the genome records with other alleles are dropped, not scored as 0
    for i in unusable:
        dos[i] = None
    keep = [i for i in range(M) if dos[i] is not None]
    sub = dict(panel, markers=[panel["markers"][i] for i in keep])
    out = score([dos[i] for i in keep], sub)
    out["panel_markers"] = M
    out["markers_with_a_matching_row"] = matched
    out["markers_dropped_other_alleles"] = len(unusable)
    out["usable_fraction"] = round(usable, 4)
    print(json.dumps(out, indent=1, sort_keys=True))


def cmd_selftest(a):
    """Score a synthetic genome: ALT copies drawn from one reference population's
    own frequencies. No real genome is read."""
    import random
    panel = json.load(open(a.panel))
    rnd = random.Random(a.seed)
    k = panel["populations"].index(a.population)
    dos = [sum(1 for _ in range(2) if rnd.random() < row[4][k])
           for row in panel["markers"]]
    print(json.dumps(score(dos, panel), indent=1, sort_keys=True))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    e = sub.add_parser("extract")
    e.add_argument("--chrom", required=True)
    e.add_argument("--vcf", required=True)
    e.add_argument("--mask", required=True, help="bgzipped+tabixed strict-mask BED")
    e.add_argument("--work", required=True)
    e.add_argument("--spacing", type=int, default=1000)
    e.add_argument("--afmin", type=float, default=0.02)
    e.set_defaults(fn=cmd_extract)

    b = sub.add_parser("build")
    b.add_argument("--work", required=True)
    b.add_argument("--out", required=True)
    b.add_argument("--markers", type=int, default=20000)
    b.add_argument("--sample-panel", default="integrated_call_samples_v3.20130502.ALL.panel")
    b.add_argument("--config", help="JSON with groups/group_labels/temper/"
                   "thresholds; defaults to DEFAULT_CONFIG (research.md J2-J5)")
    b.set_defaults(fn=cmd_build)

    s = sub.add_parser("score")
    s.add_argument("--panel", required=True)
    s.add_argument("--genome", required=True)
    s.set_defaults(fn=cmd_score)

    t = sub.add_parser("selftest")
    t.add_argument("--panel", required=True)
    t.add_argument("--population", default="FIN")
    t.add_argument("--seed", type=int, default=1)
    t.set_defaults(fn=cmd_selftest)

    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
