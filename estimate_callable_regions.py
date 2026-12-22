#!/usr/bin/env python3
"""Estimate a genome's `callable_regions` track from its own VCF, when no real
coverage track (mosdepth/GATK/gVCF, see build_callable_regions.py) was uploaded.

A variants-only VCF has no reference blocks, so it can't say which stretches between
calls were sequenced. But a DeepVariant VCF reports read depth (FORMAT/DP) at every
candidate site — PASS variants and RefCall/LowQual sites alike, roughly one every few
hundred bp on a 30x genome. If two neighbouring candidate sites are both well covered
and close together, the stretch between them was almost certainly read too. So:

  * the stretch between consecutive DP-carrying records on a chromosome, at most
    --max-gap bp apart, is `callable` if both ends have DP >= --callable-min-dp,
    `low_coverage` if both have positive DP >= --low-min-dp, else `no_coverage`;
  * a gap wider than --max-gap is left untracked (no row), which PRS scoring treats
    as no-data (mean-imputed) rather than asserting hom-ref.

Leaving a gap untracked is NOT free: where the gaps fall depends on the genome's own
variants, so stretches without candidate sites are mostly covered hom-ref deserts.
Mean-imputing them drops real hom-ref signal and shrinks scores toward the panel mean
(on a 30x DeepVariant WGS, max-gap 1000 left >half the genome untracked; from ~20kb
the callable total plateaus at ~2.7Gb, i.e. only genuine gaps remain). Hence the
20kb default. Run on the RAW upload (before PASS filtering) so RefCall sites
contribute their depth.

  estimate_callable_regions.py input.vcf.gz --genome result.sqlite

Writes the estimated BED next to the genome (callable.estimated.bed) and ingests it
via build_callable_regions.build. The database marks the track as estimated and
masks failed genotypes, even when the VCF carries no depth. Exit 2 if there is
neither usable depth nor a filtered site. Stdlib only.
"""

from __future__ import annotations

import argparse
import math
import os
import sys
import tempfile
from collections.abc import Iterator
from dataclasses import dataclass

import build_callable_regions as bcr


_Site = tuple[str, int, float]
_Estimate = tuple[str, int, int, str, float]


@dataclass(slots=True)
class _Run:
    chrom: str
    start: int
    end: int
    status: str
    depth_sum: float


def _sites(vcf_path: str) -> Iterator[_Site]:
    """Yield (chrom, pos, dp) for every record with a numeric FORMAT/DP (first
    sample), in file order. A VCF without FORMAT/DP yields no intervals."""
    has_dp = False
    with bcr._open(vcf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                if line.startswith("##FORMAT=<ID=DP,"):
                    has_dp = True
                elif line.startswith("#CHROM") and not has_dp:
                    return
                continue
            parts = line.rstrip("\n").split("\t", 10)
            if len(parts) < 10:
                continue
            keys = parts[8].split(":")
            if "DP" not in keys:
                continue
            vals = parts[9].split(":")
            i = keys.index("DP")
            if i >= len(vals):
                continue
            try:
                depth = float(vals[i])  # some callers write decimals
            except ValueError:
                continue
            if 0 <= depth < math.inf:
                yield parts[0], int(parts[1]), depth


def _distinct_sites(vcf_path: str) -> Iterator[_Site]:
    """Collapse all records at a position before grading either adjacent span."""
    pending = None
    for chrom, pos, dp in _sites(vcf_path):
        if pending is not None:
            if pending[0] == chrom and pending[1] == pos:
                dp = min(dp, pending[2])
            else:
                yield pending
        pending = chrom, pos, dp
    if pending is not None:
        yield pending


def estimate(vcf_path: str, max_gap: int = 20000, callable_min: float = 10.0,
             low_min: float = 1.0) -> Iterator[_Estimate]:
    """Yield merged BED rows (chrom, start0, end, status, mean_dp). Each segment
    between consecutive sites a, b (<= max_gap apart) covers 1-based a..b-1, i.e.
    BED [a-1, b-1); a run is closed through its last site. Adjacent segments of the
    same status merge; mean_dp is the length-weighted mean of endpoint depths."""
    bcr.validate_thresholds(callable_min, low_min)
    run: _Run | None = None

    def flush() -> Iterator[_Estimate]:
        if run is not None and run.end > run.start:
            mean = round(run.depth_sum / (run.end - run.start), 1)
            yield run.chrom, run.start, run.end, run.status, mean

    prev = None
    for chrom, pos, dp in _distinct_sites(vcf_path):
        if prev is not None and prev[0] == chrom and 0 < pos - prev[1] <= max_gap:
            st = bcr.classify(min(dp, prev[2]), callable_min, low_min)
            seg_len = pos - prev[1]
            seg_dp = (dp + prev[2]) / 2 * seg_len
            if run is not None and run.chrom == chrom and run.status == st and run.end == prev[1] - 1:
                run.end = pos - 1
                run.depth_sum += seg_dp
            else:
                yield from flush()
                run = _Run(chrom, prev[1] - 1, pos - 1, st, seg_dp)
        else:
            # Gap too wide (or new chromosome): close the open run through its last site.
            if run is not None and prev is not None and run.end == prev[1] - 1:
                run.end += 1
                run.depth_sum += prev[2]
            yield from flush()
            run = None
        prev = (chrom, pos, dp)
    if run is not None and prev is not None and run.end == prev[1] - 1:
        run.end += 1
        run.depth_sum += prev[2]
    yield from flush()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Estimate callable_regions from a VCF's "
                                 "per-site depth and ingest it.")
    ap.add_argument("vcf", help="the raw uploaded VCF (plain or gzipped)")
    ap.add_argument("--genome", required=True, help="the run's result.sqlite")
    ap.add_argument("--max-gap", type=int, default=20000,
                    help="widest gap (bp) between sites still assumed read (default 20000)")
    ap.add_argument("--callable-min-dp", type=float, default=10.0)
    ap.add_argument("--low-min-dp", type=float, default=1.0)
    args = ap.parse_args(argv)
    for p in (args.vcf, args.genome):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            return 1
    original = os.stat(args.genome)
    bed = os.path.join(os.path.dirname(os.path.abspath(args.genome)),
                       "callable.estimated.bed")
    # Do not publish a partial sidecar or overwrite an older track on a parsing error.
    out = tempfile.NamedTemporaryFile("w", dir=os.path.dirname(bed), delete=False)
    tmp = out.name
    try:
        with out:
            out.write(bcr.ESTIMATED_HEADER + "\n")
            for row in estimate(args.vcf, args.max_gap, args.callable_min_dp,
                                args.low_min_dp):
                out.write("\t".join(map(str, row)) + "\n")
        n = bcr.build(tmp, args.genome, args.callable_min_dp, args.low_min_dp,
                      vcf_path=args.vcf, estimated=True, expected_genome=original)
        if not n:
            print("skipped: no usable depth or filtered calls", file=sys.stderr)
            return 2
        if not os.path.samestat(original, os.stat(args.genome)):
            raise RuntimeError("genome changed before publishing the estimated BED")
        os.replace(tmp, bed)
    finally:
        if os.path.exists(tmp):
            os.unlink(tmp)
    print(f"Done: {n:,} estimated callable_regions rows -> {args.genome}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
