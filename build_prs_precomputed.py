#!/usr/bin/env python3
"""Precompute per-score PRS raw scores for ONE genome, so the polygenic_scores tool is a
table lookup instead of a multi-million-row scan at query time ([[prs-scoring]]). That
scan — materialising every matched score's prs_models rows plus a genome lookup per
position — is what made the tool hang and take sessions down on dense/genome-wide scores.

The genome is the small side (~5M variant calls): load it into memory once, then stream
prs_models a single time and sum each score with the SAME _score_models the tool uses
(single source of truth — the precomputed value can't drift from a live query). Output is
a tiny prs_precomputed table written INTO the genome DB, so a new upload (a different
genome) naturally has no precompute and gets recomputed; each row is stamped with the
catalog's (size:mtime) signature so a rebuilt prs.db invalidates stale rows.

Only the expensive part — the raw dosage sum + coverage counts — is precomputed.
Percentile, coverage caveats and ancestry flags stay in the tool (they read the tiny
prs_distributions at query time), so reference-distribution changes need no rebuild here.

Defaults come from mcp_server.config, so this scores exactly the catalog + genome the
server serves. Override with --genome / --prs.
"""
from __future__ import annotations

import argparse
import os
import sqlite3
import sys
import time
from contextlib import closing

from mcp_server import config
from mcp_server.tools import _norm_chrom, _score_models, _build_callable_lookup

SCHEMA = """
DROP TABLE IF EXISTS prs_precomputed;            -- full rebuild each run (also migrates an
CREATE TABLE prs_precomputed (                   -- older schema that lacked ref_frac)
    score_id        TEXT PRIMARY KEY,
    raw_score       REAL    NOT NULL,
    variants_used   INTEGER NOT NULL,
    variants_mapped INTEGER NOT NULL,
    palindromic     INTEGER NOT NULL,
    ref_frac        REAL    NOT NULL,  -- effect==ref fraction over in-panel sites; the tool
                                       -- flags 'homref_sensitive' on coverage-less genomes
    catalog_sig     TEXT    NOT NULL   -- (size:mtime) of the prs.db scored against;
);                                     -- the tool ignores rows whose sig != its catalog
"""


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", help="genome DB to score (default: config genome)")
    ap.add_argument("--prs", help="PRS catalog DB (default: config prs)")
    args = ap.parse_args(argv)

    genome_path = args.genome or config.genome_db_path()
    prs_path = args.prs or config.prs_db_path()
    if not genome_path or not os.path.exists(genome_path):
        print(f"genome DB not found: {genome_path!r}", file=sys.stderr)
        return 1
    if not os.path.exists(prs_path):
        # No catalog to score against -> exit 2, the webapp pipeline's "skipped" code
        # (build_prs_models.py hasn't been run / data/prs.db isn't deployed).
        print(f"PRS catalog DB not found: {prs_path!r} — nothing to precompute")
        return 2

    sig = config.catalog_sig(prs_path)
    t0 = time.time()
    print(f"genome = {genome_path}\nprs    = {prs_path}\nsig    = {sig}", flush=True)

    # 1) load the genome's calls into memory, keyed exactly as the tool keys by_pos,
    # plus the optional callable-regions track so no-coverage sites are mean-imputed
    # rather than asserted hom-ref (see _score_models / _build_callable_lookup).
    by_pos: dict = {}
    with closing(sqlite3.connect(f"file:{genome_path}?mode=ro", uri=True)) as gn:
        gn.row_factory = sqlite3.Row
        n = 0
        for v in gn.execute("SELECT chrom, pos, ref, alt, gt FROM variants"):
            by_pos.setdefault((_norm_chrom(v["chrom"]), int(v["pos"])), []).append(v)
            n += 1
        callable_at = _build_callable_lookup(gn)
    print(f"loaded {n:,} genome calls -> {len(by_pos):,} positions "
          f"in {time.time() - t0:.0f}s "
          f"(callable_regions track: {'present' if callable_at else 'absent -> assume hom-ref'})",
          flush=True)

    # 2) stream prs_models per score (PK-ordered index range scan) and score it.
    rows = []
    with closing(sqlite3.connect(f"file:{prs_path}?mode=ro", uri=True)) as prs:
        prs.row_factory = sqlite3.Row
        scores = prs.execute(
            "SELECT score_id, weight_type FROM prs_scores").fetchall()
        for i, s in enumerate(scores, 1):
            mv = prs.execute(
                "SELECT chrom, pos, effect_allele, other_allele, weight, "
                "effect_allele_freq, ref_allele FROM prs_models WHERE score_id=?",
                (s["score_id"],)).fetchall()
            raw, used, mapped, pal, ref_frac = _score_models(
                mv, by_pos, s["weight_type"], callable_at)
            rows.append((s["score_id"], raw, used, mapped, int(pal), round(ref_frac, 4), sig))
            if i % 25 == 0 or i == len(scores):
                print(f"  scored {i}/{len(scores)}  "
                      f"last={s['score_id']} used={used}/{mapped}", flush=True)

    # 3) replace the genome's precompute atomically (stale-sig rows go too).
    with closing(sqlite3.connect(genome_path)) as out:
        out.executescript(SCHEMA)
        out.executemany(
            "INSERT INTO prs_precomputed VALUES (?, ?, ?, ?, ?, ?, ?)", rows)
        out.commit()
    print(f"wrote {len(rows)} precomputed scores -> {genome_path} "
          f"in {time.time() - t0:.0f}s total", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
