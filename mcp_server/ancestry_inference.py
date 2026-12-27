"""Shared SNPedia population inference for tools, lineage and summaries."""

import math
from collections.abc import Mapping
from contextlib import closing

from . import config, genotype_calls
from .errors import NotFound
from .schemas import AncestryOut
from .sqlite_checks import has_table

_Frequencies = dict[str, dict[str | None, dict[str, float]]]
SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
ANCESTRY_MIN_MARKERS = 20      # below this, report "uncertain" (Rule 11)
FREQ_EPS = 0.005              # floor for log-likelihood / "absent" genotypes


def score_ancestry(
    user_genos: Mapping[str, str | None], freq: _Frequencies,
) -> AncestryOut:
    """Pure naive-Bayes scoring. `user_genos`: rsid -> plus-strand 'A;G' genotype;
    `freq`: rsid -> {genotype -> {superpop -> af}}. Uses only markers with data for
    ALL five superpops (so coverage doesn't bias the result), scoring the user's
    genotype under each. Returns AncestryOut (uncertain below the marker floor)."""
    full = {rs for rs, gm in freq.items()
            if set(SUPERPOPS) <= {p for g in gm.values() for p in g}}
    logp = {p: 0.0 for p in SUPERPOPS}
    used = 0
    for rs, geno in user_genos.items():
        if rs not in full:
            continue
        gmap = freq[rs].get(geno)
        if gmap is None:        # the user's genotype isn't a recorded label here
            continue
        used += 1
        for p in SUPERPOPS:
            logp[p] += math.log(max(gmap.get(p, 0.0), FREQ_EPS))
    if used < ANCESTRY_MIN_MARKERS:
        return AncestryOut(superpopulation=None, confidence=0.0, markers_used=used,
                           note="too few ancestry-informative markers in the genome")
    mx = max(logp.values())
    exp = {p: math.exp(logp[p] - mx) for p in SUPERPOPS}
    z = sum(exp.values())
    post = {p: exp[p] / z for p in SUPERPOPS}
    ranked = sorted(SUPERPOPS, key=lambda p: post[p], reverse=True)
    return AncestryOut(
        superpopulation=ranked[0], confidence=round(post[ranked[0]], 3),
        runner_up=ranked[1], markers_used=used,
        posteriors={p: round(post[p], 3) for p in SUPERPOPS},
        note="approximate, superpopulation-level (naive Bayes over SNPedia HapMap "
             "frequencies); markers are LD-correlated so confidence is overstated")


def infer_population() -> AncestryOut:
    """Load SNPedia's `pop_freq` + the genome's genotypes at those markers, then score
    (via `score_ancestry`). NotFound when pop_freq isn't built."""
    with closing(config.connect_ro("snpedia")) as sn:
        if not has_table(sn, "pop_freq"):
            raise NotFound("population frequencies not built", entity="pop_freq",
                           suggestion="run build_pop_freq.py")
        freq: _Frequencies = {}            # rsid -> {genotype -> {pop -> af}}
        for r in sn.execute("SELECT rsid,population,genotype,freq FROM pop_freq"):
            freq.setdefault(r["rsid"], {}).setdefault(r["genotype"], {})[
                r["population"]] = r["freq"]
    return score_ancestry(genotype_calls.user_plus_genotypes(set(freq)), freq)
