"""Build data/prs.db — the local PRS source for the polygenic_scores tool
([[prs-scoring]]).

Ingests PGS Catalog **GRCh37-harmonised** scoring files (downloaded out-of-band into a
local directory) plus a trait_efo -> trait_category map, into four tables:

  prs_scores         one row per PGS score (metadata + published variant count)
  prs_score_topics   many-to-many score -> PGS trait_category (the topic taxonomy)
  prs_models         per-variant effect weights, keyed by GRCh37 position
  prs_distributions  populated separately by build_prs_distributions.py

The CREATE TABLE DDL lives in the single `SCHEMA` constant so the test fixture can
import and run *exactly* the production shape (no hand-rolled DDL drift). Stdlib only;
mirrors build_snpedia_db.py conventions (main(argv), PRAGMA bulk-load, --force).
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

SCRIPT_DIR = Path(__file__).resolve().parent
OUT = str(SCRIPT_DIR / "data" / "prs.db")

# Single source of truth for the production schema (fixture parity — prs-scoring spec).
SCHEMA = """
CREATE TABLE prs_scores (
    score_id TEXT PRIMARY KEY,
    trait_reported TEXT,
    trait_efo TEXT,
    weight_type TEXT,
    variants_number INTEGER,
    genome_build TEXT,
    ancestry_distribution TEXT
);
CREATE TABLE prs_score_topics (
    score_id TEXT,
    topic TEXT,
    PRIMARY KEY (score_id, topic)
);
CREATE TABLE prs_models (
    score_id TEXT,
    chrom TEXT,
    pos INTEGER,
    effect_allele TEXT,
    other_allele TEXT,
    weight REAL,
    effect_allele_freq REAL,
    PRIMARY KEY (score_id, chrom, pos)
);
CREATE TABLE prs_distributions (
    score_id TEXT,
    reference_population TEXT,
    stats_json TEXT,
    panel TEXT,
    n INTEGER,
    PRIMARY KEY (score_id, reference_population)
);
"""

_INDEXES = """
CREATE INDEX IF NOT EXISTS idx_prs_models_pos ON prs_models(chrom, pos);
CREATE INDEX IF NOT EXISTS idx_prs_score_topics_topic ON prs_score_topics(topic);
"""

_WEIGHT_TYPES = {"beta", "OR", "HR"}


def create_schema(conn: sqlite3.Connection) -> None:
    """Drop + (re)create the four tables from the shared DDL. Idempotent."""
    for tbl in ("prs_distributions", "prs_models", "prs_score_topics", "prs_scores"):
        conn.execute(f"DROP TABLE IF EXISTS {tbl}")
    conn.executescript(SCHEMA)


def _open(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_scorefile(path: str) -> tuple[dict, list[dict]]:
    """Parse one PGS Catalog scoring file -> (meta, variants). `meta` is the `#key=value`
    header (pgs_id, trait_reported, trait_efo, weight_type, variants_number,
    genome_build). `variants` are dicts with chrom/pos (harmonised hm_ when present),
    effect_allele, other_allele, weight, freq — rows without a usable GRCh37 position or
    weight are dropped (harmonisation failures)."""
    meta: dict[str, str] = {}
    cols: list[str] | None = None
    variants: list[dict] = []
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                if "=" in line:
                    k, v = line[1:].split("=", 1)
                    meta[k.strip()] = v.strip()
                continue
            if cols is None:
                cols = line.split("\t")
                continue
            row = dict(zip(cols, line.split("\t")))
            chrom = row.get("hm_chr") or row.get("chr_name")
            pos = row.get("hm_pos") or row.get("chr_position")
            ea = row.get("effect_allele")
            ow = row.get("effect_weight")
            if not (chrom and pos and ea and ow):
                continue  # unmappable / weightless harmonisation failure -> drop
            try:
                pos_i, weight = int(pos), float(ow)
            except ValueError:
                continue
            freq = row.get("allelefrequency_effect") or row.get("hm_inferOtherAllele_freq")
            try:
                freq_f = float(freq) if freq not in (None, "", "NR") else None
            except ValueError:
                freq_f = None
            variants.append({
                "chrom": str(chrom), "pos": pos_i,
                "effect_allele": ea.upper(),
                "other_allele": (row.get("other_allele")
                                 or row.get("hm_inferOtherAllele") or "").upper() or None,
                "weight": weight, "freq": freq_f})
    return meta, variants


def _efos(meta: dict) -> list[str]:
    raw = meta.get("trait_efo") or meta.get("trait_mapped_efo") or ""
    return [e.strip() for e in raw.replace("|", ",").split(",") if e.strip()]


def ingest(scores_dir: str, categories: dict[str, list[str]], out: str) -> dict:
    """Ingest every scoring file under `scores_dir` into `out`. `categories` maps an
    EFO id -> category labels. Returns counters."""
    conn = sqlite3.connect(out)
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")
    create_schema(conn)
    n_scores = n_variants = n_topics = n_skipped = 0
    try:
        files = sorted(f for f in os.listdir(scores_dir)
                       if f.endswith((".txt", ".txt.gz", ".tsv", ".tsv.gz")))
        for fname in files:
            meta, variants = parse_scorefile(os.path.join(scores_dir, fname))
            score_id = meta.get("pgs_id") or os.path.splitext(fname.split(".")[0])[0]
            wtype = (meta.get("weight_type") or "").strip()
            # OR/HR are summed in log space; an unrecognised scale is unsafe to guess.
            if wtype not in _WEIGHT_TYPES:
                print(f"  skip {score_id}: weight_type={wtype!r} not in {_WEIGHT_TYPES}",
                      file=sys.stderr)
                n_skipped += 1
                continue
            if not variants:
                print(f"  skip {score_id}: no mappable variants", file=sys.stderr)
                n_skipped += 1
                continue
            try:
                vnum = int(meta.get("variants_number") or len(variants))
            except ValueError:
                vnum = len(variants)
            efos = _efos(meta)
            conn.execute(
                "INSERT OR REPLACE INTO prs_scores VALUES (?,?,?,?,?,?,?)",
                (score_id, meta.get("trait_reported"), ",".join(efos), wtype, vnum,
                 meta.get("genome_build"), meta.get("ancestry_distribution")))
            topics = sorted({t for e in efos for t in categories.get(e, [])})
            conn.executemany(
                "INSERT OR IGNORE INTO prs_score_topics VALUES (?,?)",
                [(score_id, t) for t in topics])
            n_topics += len(topics)
            conn.executemany(
                "INSERT OR REPLACE INTO prs_models VALUES (?,?,?,?,?,?,?)",
                [(score_id, v["chrom"], v["pos"], v["effect_allele"], v["other_allele"],
                  v["weight"], v["freq"]) for v in variants])
            n_scores += 1
            n_variants += len(variants)
        conn.executescript(_INDEXES)
        conn.commit()
    finally:
        conn.close()
    return {"scores": n_scores, "variants": n_variants, "topics": n_topics,
            "skipped": n_skipped}


def _load_categories(path: str | None) -> dict[str, list[str]]:
    if not path:
        return {}
    with open(path) as fh:
        raw = json.load(fh)
    # JSON: { "EFO_0000305": ["Cancer"], ... } (a bare string is allowed too)
    return {k: ([v] if isinstance(v, str) else list(v)) for k, v in raw.items()}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build data/prs.db for the MCP server.")
    ap.add_argument("--scores-dir", required=True,
                    help="directory of PGS Catalog GRCh37-harmonised scoring files")
    ap.add_argument("--categories",
                    help="JSON map EFO id -> trait_category label(s) (the topics)")
    ap.add_argument("-o", "--output", default=OUT)
    ap.add_argument("--force", action="store_true",
                    help="rebuild even if the output DB exists")
    args = ap.parse_args(argv)

    if os.path.exists(args.output) and not args.force:
        print(f"{args.output} exists; use --force to rebuild", file=sys.stderr)
        return 0
    if not os.path.isdir(args.scores_dir):
        print(f"ERROR: scores-dir not found: {args.scores_dir}", file=sys.stderr)
        return 2
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    cats = _load_categories(args.categories)
    counts = ingest(args.scores_dir, cats, args.output)
    print(f"built {args.output}: {counts['scores']} scores, {counts['variants']} "
          f"variants, {counts['topics']} topic links, {counts['skipped']} skipped",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
