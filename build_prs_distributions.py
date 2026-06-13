"""Build the prs_distributions table — the percentile reference for polygenic_scores
([[prs-scoring]]).

Scores a public 1000 Genomes GRCh37 panel with every ingested PGS model, grouped by
superpopulation, and stores a sorted raw-score lattice per (score_id, reference_population)
so query time can map a raw score -> percentile by binary search. Panel samples missing a
model variant are **mean-imputed** identically to query time (2*effect_allele_freq), so
the user and the panel are scored on the same variant set.

Reads `data/prs.db` (built by build_prs_models.py), a panel VCF (optionally gzipped) and
its sample->superpopulation map (the 1000G `*.panel` TSV: sample, pop, super_pop, ...).
Reuses the query-time dosage/imputation helpers from mcp_server.tools — one definition.
Stdlib only; resumable (skip present (score, pop) rows unless --force).
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import sqlite3
import sys
from pathlib import Path

from mcp_server.tools import _effect_dosage, _gt_alleles

SCRIPT_DIR = Path(__file__).resolve().parent
PRS_DB = str(SCRIPT_DIR / "data" / "prs.db")
_MAX_LATTICE = 1001  # downsample big panels to this many sorted breakpoints


def _open(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def _norm_chrom(c: str) -> str:
    return c[3:] if c.lower().startswith("chr") else c


def load_samples(path: str) -> dict[str, str]:
    """sample -> super_pop from a 1000G panel TSV (header has 'sample' and 'super_pop')."""
    out: dict[str, str] = {}
    with _open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            si, pi = header.index("sample"), header.index("super_pop")
        except ValueError:
            si, pi = 0, 2  # 1000G default column order
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(si, pi) and f[si]:
                out[f[si]] = f[pi]
    return out


def load_models(prs_db: str) -> dict[str, dict]:
    """{score_id: {weight_type, variants: {(chrom,pos): (ea, oa, w, freq)}}}."""
    conn = sqlite3.connect(prs_db)
    conn.row_factory = sqlite3.Row
    out: dict[str, dict] = {}
    try:
        for r in conn.execute("SELECT score_id, weight_type FROM prs_scores"):
            out[r["score_id"]] = {"weight_type": r["weight_type"], "variants": {}}
        for r in conn.execute("SELECT score_id,chrom,pos,effect_allele,other_allele,"
                              "weight,effect_allele_freq FROM prs_models"):
            s = out.get(r["score_id"])
            if s is not None:
                s["variants"][(_norm_chrom(str(r["chrom"])), int(r["pos"]))] = (
                    r["effect_allele"], r["other_allele"], r["weight"],
                    r["effect_allele_freq"])
    finally:
        conn.close()
    return out


def read_panel(vcf: str, positions: set) -> tuple[list[str], dict]:
    """Stream a VCF, keeping only rows at `positions`. Returns (samples, calls) where
    calls[(chrom,pos)] = (ref, alt, [gt per sample])."""
    samples: list[str] = []
    calls: dict = {}
    with _open(vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = f[9:]
                continue
            chrom, pos = _norm_chrom(f[0]), int(f[1])
            if (chrom, pos) not in positions:
                continue
            ref, alt, fmt = f[3], f[4], f[8].split(":")
            gi = fmt.index("GT") if "GT" in fmt else 0
            gts = [s.split(":")[gi] if s else "./." for s in f[9:]]
            calls[(chrom, pos)] = (ref, alt, gts)
    return samples, calls


def _score_sample(variants: dict, weight_type: str, sample_idx: int, calls: dict) -> float:
    raw = 0.0
    for (chrom, pos), (ea, oa, w, freq) in variants.items():
        if weight_type in ("OR", "HR"):
            try:
                w = math.log(w)
            except (ValueError, TypeError):
                continue
        dosage = None
        call = calls.get((chrom, pos))
        if call is not None:
            ref, alt, gts = call
            al = _gt_alleles(gts[sample_idx], ref, alt)
            if al and len(al) == 2:
                d, _ = _effect_dosage(al, ea, oa)
                dosage = d
        if dosage is None:  # mean-impute, exactly as query time
            dosage = 2.0 * (freq or 0.0)
        raw += w * dosage
    return raw


def _lattice(raws: list[float]) -> list[float]:
    raws = sorted(raws)
    if len(raws) <= _MAX_LATTICE:
        return raws
    step = (len(raws) - 1) / (_MAX_LATTICE - 1)
    return [raws[round(i * step)] for i in range(_MAX_LATTICE)]


def build(prs_db: str, vcf: str, samples_path: str, panel_name: str,
          min_n: int, force: bool) -> dict:
    models = load_models(prs_db)
    sample_pop = load_samples(samples_path)
    positions = {p for m in models.values() for p in m["variants"]}
    panel_samples, calls = read_panel(vcf, positions)

    conn = sqlite3.connect(prs_db)
    conn.row_factory = sqlite3.Row
    existing = set()
    if not force:
        existing = {(r["score_id"], r["reference_population"]) for r in
                    conn.execute("SELECT score_id,reference_population FROM prs_distributions")}
    written = skipped = 0
    try:
        for sid, m in models.items():
            # raw score per panel sample, grouped by superpopulation
            by_pop: dict[str, list[float]] = {}
            for idx, name in enumerate(panel_samples):
                pop = sample_pop.get(name)
                if not pop:
                    continue
                by_pop.setdefault(pop, []).append(
                    _score_sample(m["variants"], m["weight_type"], idx, calls))
            for pop, raws in by_pop.items():
                if len(raws) < min_n or (sid, pop) in existing:
                    skipped += 1
                    continue
                conn.execute(
                    "INSERT OR REPLACE INTO prs_distributions VALUES (?,?,?,?,?)",
                    (sid, pop, json.dumps(_lattice(raws)), panel_name, len(raws)))
                written += 1
        conn.commit()
    finally:
        conn.close()
    return {"written": written, "skipped": skipped,
            "samples": len(panel_samples), "scores": len(models)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build prs_distributions in data/prs.db.")
    ap.add_argument("--prs-db", default=PRS_DB)
    ap.add_argument("--panel", required=True, help="1000G GRCh37 genotype VCF (.vcf/.vcf.gz)")
    ap.add_argument("--samples", required=True,
                    help="sample->super_pop TSV (1000G *.panel)")
    ap.add_argument("--panel-name", default="1000G")
    ap.add_argument("--min-n", type=int, default=1,
                    help="minimum samples per (score, superpop) to store a distribution")
    ap.add_argument("--force", action="store_true",
                    help="recompute distributions already present")
    args = ap.parse_args(argv)

    if not os.path.exists(args.prs_db):
        print(f"ERROR: prs-db not found: {args.prs_db} (run build_prs_models.py first)",
              file=sys.stderr)
        return 2
    for p in (args.panel, args.samples):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            return 2
    c = build(args.prs_db, args.panel, args.samples, args.panel_name,
              args.min_n, args.force)
    print(f"distributions: {c['written']} written, {c['skipped']} skipped "
          f"({c['scores']} scores x {c['samples']} panel samples)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
