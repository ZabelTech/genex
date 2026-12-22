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
import hashlib
import json
import math
import os
import re
import sqlite3
import sys
import zlib
from contextlib import contextmanager
from collections.abc import Iterator
from pathlib import Path
from typing import IO, TypedDict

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
    ref_allele TEXT             -- filled from the reference panel
);
CREATE INDEX idx_prs_models_score ON prs_models(score_id,chrom,pos);
CREATE TABLE prs_distributions (
    score_id TEXT,
    reference_population TEXT,
    stats_json TEXT,
    panel TEXT,
    n INTEGER,
    PRIMARY KEY (score_id, reference_population)
);
CREATE TABLE prs_meta (          -- build provenance. 'distributions_version' = the scoring
    key TEXT PRIMARY KEY,        -- version the distributions + panel_eaf were built for
    value TEXT                   -- (build_prs_distributions --fill-eaf); the tool withholds
);                               -- percentiles from distributions of any other version
"""

_INDEXES = """
CREATE INDEX IF NOT EXISTS idx_prs_models_pos ON prs_models(chrom, pos);
CREATE INDEX IF NOT EXISTS idx_prs_score_topics_topic ON prs_score_topics(topic);
"""

# Accepted #weight_type tokens (the scoring file header). Two scales:
#   - additive (summed directly): `beta` and the already-log-transformed ratios
#     `log(OR)`/`ln(OR)`/`log(HR)` — their effect_weight column is already log-space.
#   - raw ratios (log-transformed at scoring time): bare `OR`/`HR`.
# The scoring code (polygenic_scores.read_scores, build_prs_distributions._accumulate)
# log()s ONLY the bare `OR`/`HR` tokens, so the additive scales fall through and are
# summed as-is. `NR` (scale not reported) and custom scales (metaGRS, Dosage, …) stay
# skipped — their weights can't be safely summed. Accepting log(OR)/log(HR) is what
# lets odds-ratio/hazard-ratio disease scores (CAD, T2D, stroke, cancers) be ingested.
# The header casing is inconsistent across the catalog (e.g. 'BETA' vs 'beta'), so match
# case-insensitively and store the canonical token below (the scoring code keys on it).
_WEIGHT_CANON = {"beta": "beta", "or": "OR", "hr": "HR",
                 "log(or)": "log(OR)", "ln(or)": "ln(OR)", "log(hr)": "log(HR)"}


def _execute_ddl(conn: sqlite3.Connection, script: str) -> None:
    # executescript implicitly commits an outer transaction.
    statement = ""
    for line in script.splitlines(keepends=True):
        statement += line
        if sqlite3.complete_statement(statement):
            conn.execute(statement)
            statement = ""


def create_schema(conn: sqlite3.Connection) -> None:
    """Drop + (re)create the tables from the shared DDL. Idempotent."""
    for tbl in ("prs_changed_models", "prs_meta", "prs_distributions", "prs_models", "prs_score_topics",
                "prs_scores"):
        conn.execute(f"DROP TABLE IF EXISTS {tbl}")
    _execute_ddl(conn, SCHEMA)


class Variant(TypedDict):
    chrom: str
    pos: int
    effect_allele: str
    other_allele: str | None
    weight: float
    freq: float | None


def _open(path: str) -> IO[str]:
    return (gzip.open(path, "rt", encoding="utf-8", newline="") if path.endswith(".gz")
            else open(path, encoding="utf-8", newline=""))


def source_version(path: str) -> tuple[int, int, int, int, int]:
    st = os.stat(path)
    return st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


# A score adds weight times copies. These weights count once from one copy on, only
# with two copies, or for several sites together.
_NOT_ADDITIVE = ("is_dominant", "is_recessive", "is_interaction")


def _variant(row: dict[str, str], coord: tuple[str, str]) -> Variant | None:
    """Drop unusable positions or weights, retaining missing frequencies for panel fill."""
    chrom = (row.get(coord[0]) or "").strip()
    pos = row.get(coord[1])
    ea = row.get("effect_allele")
    ow = row.get("effect_weight")
    if not (chrom and pos and ea and ow):
        return None
    if any((row.get(flag) or "").strip().lower() == "true" for flag in _NOT_ADDITIVE):
        return None
    try:
        pos_i, weight = int(pos), float(ow)
    except ValueError:
        return None
    if pos_i <= 0 or chrom.upper() in (".", "NA", "NR") or not math.isfinite(weight):
        return None
    freq = row.get("allelefrequency_effect") or row.get("hm_inferOtherAllele_freq")
    try:
        freq_f = float(freq) if freq and freq != "NR" else None
    except ValueError:
        freq_f = None
    if freq_f is not None and not 0 <= freq_f <= 1:
        freq_f = None
    return {"chrom": chrom, "pos": pos_i, "effect_allele": ea.upper(),
            "other_allele": (row.get("other_allele")
                             or row.get("hm_inferOtherAllele") or "").upper() or None,
            "weight": weight, "freq": freq_f}


def parse_scorefile(
    path: str, *, incremental: bool = False,
) -> tuple[dict[str, str], list[Variant]]:
    """Parse one PGS Catalog scoring file -> (meta, variants). `meta` is the `#key=value`
    header (pgs_id, trait_reported, trait_efo, weight_type, variants_number,
    genome_build). `variants` are dicts with chrom/pos (a complete GRCh37 pair),
    effect_allele, other_allele, weight, freq — rows without a usable GRCh37 position or
    additive weight are dropped and stay in the published total."""
    meta: dict[str, str] = {}
    cols: list[str] | None = None
    variants: list[Variant] = []
    digest = hashlib.sha256()
    seen = 0
    check_tail = incremental and not path.endswith(".gz")
    with _open(path) as fh:
        for line in fh:
            digest.update(line.encode("utf-8"))
            if check_tail and not line.endswith("\n"):
                raise EOFError(f"{path}: incomplete final line during incremental ingest")
            line = line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                if "=" in line:
                    k, v = line[1:].split("=", 1)
                    if k.strip() == "pgs_id" and "pgs_id" in meta and meta["pgs_id"] != v.strip():
                        raise ValueError(f"conflicting header identifiers in {path}")
                    if k.strip() != "_source_sha256":
                        meta[k.strip()] = v.strip()
                continue
            if cols is None:
                cols = line.split("\t")
                # Choose a coordinate system once per file. A blank harmonised
                # coordinate means mapping failed, even when the source has a
                # position with the same chromosome name.
                build: str | None
                headers = {k.lower(): v.lower() for k, v in meta.items()}
                if "hm_chr" in cols or "hm_pos" in cols or "hmpos_build" in headers:
                    coord = ("hm_chr", "hm_pos")
                    # Older files may omit the target header. Their input
                    # contract is the Catalog's GRCh37-harmonised export.
                    build = headers.get("hmpos_build", "grch37")
                else:
                    coord = ("chr_name", "chr_position")
                    build = headers.get("genome_build")
                if build not in ("grch37", "hg19"):
                    print(f"  skip {meta.get('pgs_id') or path}: unverified GRCh37 "
                          f"coordinates (build={build!r})", file=sys.stderr)
                    return meta, []
                continue
            seen += 1
            values = line.split("\t")
            if len(values) < len(cols):
                raise EOFError(f"incomplete row {seen} in {path}")
            # Extra trailing fields have no header. Short rows were rejected above.
            row = dict(zip(cols, values, strict=False))
            variant = _variant(row, coord)
            if variant is not None:
                variants.append(variant)
    # A growing plain-text download can end on a perfectly valid row. Count
    # source lines before dropping unmapped rows, which are normal in hmPOS.
    declared = meta.get("variants_number", "")
    if declared.isascii() and declared.isdecimal() and seen < int(declared):
        raise EOFError(f"{path}: received {seen} of {declared} declared variants")
    if seen > len(variants):
        print(f"  {meta.get('pgs_id') or path}: dropped {seen - len(variants)}/{seen} "
              "rows without a usable GRCh37 coordinate, allele or additive weight",
              file=sys.stderr)
        # A missing published total must not make mapping loss disappear.
        if not meta.get("variants_number"):
            meta["variants_number"] = str(seen)
    meta["_source_sha256"] = digest.hexdigest()
    return meta, variants


def _efos(meta: dict[str, str]) -> list[str]:
    raw = meta.get("trait_efo") or meta.get("trait_mapped_efo") or ""
    return [e.strip() for e in raw.replace("|", ",").split(",") if e.strip()]


def complete_scores(conn: sqlite3.Connection) -> set[str]:
    """Old interrupted imports could commit metadata alone. Probe the model PK
    once per score. Comparing with variants_number would reject legitimate
    harmonisation losses and require a scan of hundreds of millions of rows.
    """
    return {r[0] for r in conn.execute(
        "SELECT s.score_id FROM prs_scores s WHERE EXISTS "
        "(SELECT 1 FROM prs_models m WHERE m.score_id=s.score_id)")}


def score_identity(fname: str, meta: dict[str, str]) -> str:
    prefix = fname.split("_")[0].split(".")[0]
    sid = meta.get("pgs_id") or prefix
    if not re.fullmatch(r"[A-Za-z0-9._-]+", sid) or sid in (".", ".."):
        raise ValueError(f"invalid score identity in {fname}")
    if re.fullmatch(r"PGS[0-9]+", prefix) and sid != prefix:
        raise ValueError(f"score identity {sid} disagrees with {fname}")
    return sid


def verify_retry(conn: sqlite3.Connection, sid: str, meta: dict[str, str]) -> None:
    row = conn.execute("SELECT value FROM prs_meta WHERE key=?", ("source_sha256:" + sid,)).fetchone()
    if not row or row[0] != meta.get("_source_sha256"):
        raise ValueError(f"conflicting or unverified source for {sid}")


def check_duplicate_sources(directory: str, files: list[str]) -> None:
    """Reject conflicting sources already present together, before committing either."""
    groups: dict[str, list[str]] = {}
    for fname in files:
        path = os.path.join(directory, fname)
        try:
            with _open(path) as source:
                header = {}
                for line in source:
                    if not line.startswith("#"):
                        break
                    key, _, value = line[1:].partition("=")
                    header[key.strip()] = value.strip()
        except (OSError, EOFError, UnicodeError, zlib.error):
            continue  # The per-file parser reports and defers incomplete downloads.
        groups.setdefault(score_identity(fname, header), []).append(path)
    for sid, paths in groups.items():
        if len(paths) < 2:
            continue
        digests = set()
        for path in paths:
            with _open(path) as source:
                digest = hashlib.sha256()
                for line in source:
                    digest.update(line.encode("utf-8"))
                digests.add(digest.digest())
        if len(digests) != 1:
            raise ValueError(f"conflicting sources for {sid}")


@contextmanager
def _score_transaction(conn: sqlite3.Connection) -> Iterator[None]:
    conn.execute("SAVEPOINT import_score")
    try:
        yield
    except BaseException:
        conn.execute("ROLLBACK TO import_score")
        raise
    finally:
        conn.execute("RELEASE import_score")


def insert_score(conn: sqlite3.Connection, score_id: str, meta: dict[str, str],
                 variants: list[Variant], categories: dict[str, list[str]], wtype: str) -> int | None:
    """Commit a score and all dependent rows together, including orphan repairs."""
    if not variants:
        raise ValueError(f"{score_id} has no model rows")
    try:
        vnum = int(meta.get("variants_number") or len(variants))
    except ValueError:
        vnum = len(variants)
    efos = _efos(meta)
    topics = sorted({t for e in efos for t in categories.get(e, [])})
    with _score_transaction(conn):
        # Serialize the authoritative existence check with the model insert,
        # even if another importer finished after our directory scan.
        conn.execute("UPDATE prs_meta SET value=value WHERE 0")
        if conn.execute("SELECT 1 FROM prs_models WHERE score_id=? LIMIT 1", (score_id,)).fetchone():
            verify_retry(conn, score_id, meta)
            return None
        conn.execute("INSERT OR REPLACE INTO prs_meta VALUES (?,?)",
                     ("source_sha256:" + score_id, meta["_source_sha256"]))
        conn.execute(
            "INSERT OR REPLACE INTO prs_scores VALUES (?,?,?,?,?,?,?)",
            (score_id, meta.get("trait_reported"), ",".join(efos), wtype, vnum,
             "GRCh37", meta.get("ancestry_distribution")))
        # Clear any old topic links and stale reference rows when recovering
        # an incomplete score. Other scores' panel data stays intact.
        conn.execute("DELETE FROM prs_score_topics WHERE score_id=?", (score_id,))
        conn.execute("DELETE FROM prs_distributions WHERE score_id=?", (score_id,))
        conn.executemany("INSERT INTO prs_score_topics VALUES (?,?)",
                         ((score_id, t) for t in topics))
        # panel_eaf is added by --fill-eaf. New weights have no panel data yet.
        conn.executemany(
            "INSERT INTO prs_models "
            "(score_id,chrom,pos,effect_allele,other_allele,weight,effect_allele_freq,"
            "ref_allele) VALUES (?,?,?,?,?,?,?,NULL)",
            ((score_id, v["chrom"], v["pos"], v["effect_allele"], v["other_allele"],
              v["weight"], v["freq"]) for v in variants))
    return len(topics)


def ingest(scores_dir: str, categories: dict[str, list[str]], out: str,
           incremental: bool = False) -> dict[str, int]:
    """Ingest every scoring file under `scores_dir` into `out`. `categories` maps an
    EFO id -> category labels. Returns counters.

    `incremental` adds only scores not already in the DB and keeps existing rows (no
    drop-and-rebuild), committing per file — so it is resumable and safe to re-run while
    files are still downloading: a truncated/unreadable file is *deferred* (counted, not
    fatal) and picked up by a later pass once complete. This is what lets downloads and
    ingest overlap. Both builders use one durable transaction per score."""
    conn = sqlite3.connect(out)
    have = conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                        "AND name='prs_scores'").fetchone()
    n_scores = n_variants = n_topics = n_skipped = n_deferred = 0
    try:
        if not have:
            create_schema(conn)
        files = sorted(f for f in os.listdir(scores_dir)
                       if f.endswith((".txt", ".txt.gz", ".tsv", ".tsv.gz")))
        check_duplicate_sources(scores_dir, files)
        if not incremental:
            conn.execute("BEGIN IMMEDIATE")
            if have:
                create_schema(conn)
        existing = complete_scores(conn)
        for fname in files:
            # A large previous model must not stay alive during the next parse.
            variants: list[Variant] = []
            try:
                path = os.path.join(scores_dir, fname)
                version = source_version(path)
                meta, variants = parse_scorefile(path, incremental=incremental)
                if source_version(path) != version:
                    raise EOFError(f"source changed while reading {fname}")
            except (OSError, EOFError, UnicodeError, zlib.error) as e:
                # A file still downloading (bad magic / truncated / corrupt deflate) lands
                # here -> defer, don't die; a later pass ingests it once complete.
                print(f"  defer {fname}: unreadable ({type(e).__name__}); retry next pass",
                      file=sys.stderr)
                n_deferred += 1
                continue
            score_id = score_identity(fname, meta)
            if score_id in existing:
                verify_retry(conn, score_id, meta)
                continue
            raw_wtype = (meta.get("weight_type") or "").strip()
            # OR/HR are summed in log space; an unrecognised scale is unsafe to guess.
            # Match case-insensitively, store the canonical token.
            wtype = _WEIGHT_CANON.get(raw_wtype.lower())
            if wtype is None:
                print(f"  skip {score_id}: weight_type={raw_wtype!r} not accepted "
                      f"({sorted(set(_WEIGHT_CANON.values()))})", file=sys.stderr)
                n_skipped += 1
                continue
            if not variants:
                print(f"  skip {score_id}: no mappable variants", file=sys.stderr)
                n_skipped += 1
                continue
            added_topics = insert_score(conn, score_id, meta, variants, categories, wtype)
            existing.add(score_id)
            if added_topics is None:
                continue
            n_topics += added_topics
            n_scores += 1
            n_variants += len(variants)
        if have and not incremental and n_deferred:
            raise ValueError("incomplete replacement catalog")
        _execute_ddl(conn, _INDEXES)
        conn.commit()
    finally:
        conn.close()
    return {"scores": n_scores, "variants": n_variants, "topics": n_topics,
            "skipped": n_skipped, "deferred": n_deferred}


def _load_categories(path: str | None) -> dict[str, list[str]]:
    if not path:
        return {}
    with open(path) as fh:
        raw: object = json.load(fh)
    if not isinstance(raw, dict):
        raise ValueError("expected a JSON object mapping identifiers to categories")
    categories: dict[str, list[str]] = {}
    for key, labels in raw.items():
        if isinstance(labels, str):
            labels = [labels]
        if not isinstance(labels, list) or not all(isinstance(v, str) for v in labels):
            raise ValueError(f"expected a category name or list of names for {key}")
        categories[key] = labels
    return categories


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Build data/prs.db for the MCP server.")
    ap.add_argument("--scores-dir", required=True,
                    help="directory of PGS Catalog GRCh37-harmonised scoring files")
    ap.add_argument("--categories",
                    help="JSON map EFO id -> trait_category label(s) (the topics)")
    ap.add_argument("-o", "--output", default=OUT)
    ap.add_argument("--force", action="store_true",
                    help="rebuild even if the output DB exists")
    ap.add_argument("--incremental", action="store_true",
                    help="add only scores not already in the DB, keeping existing rows "
                         "(no drop-and-rebuild). Resumable and safe to re-run while files "
                         "are still downloading — unreadable/partial files are deferred to "
                         "a later pass. Loop this alongside the downloader to overlap them.")
    ap.add_argument("--manifest",
                    help="file of expected PGS score IDs (one per line); after ingest, "
                         "report any missing and exit 3 (fail loud on an incomplete "
                         "catalog). Use as the overlap loop's stop condition.")
    args = ap.parse_args(argv)

    if os.path.exists(args.output) and not args.force and not args.incremental:
        print(f"{args.output} exists; use --force to rebuild or --incremental to add to it",
              file=sys.stderr)
        return 0
    if not os.path.isdir(args.scores_dir):
        print(f"ERROR: scores-dir not found: {args.scores_dir}", file=sys.stderr)
        return 2
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    cats = _load_categories(args.categories)
    counts = ingest(args.scores_dir, cats, args.output, incremental=args.incremental)
    print(f"{'updated' if args.incremental else 'built'} {args.output}: {counts['scores']} "
          f"{'new ' if args.incremental else ''}scores, {counts['variants']} variants, "
          f"{counts['topics']} topic links, {counts['skipped']} skipped, "
          f"{counts['deferred']} deferred", file=sys.stderr)
    if args.manifest:
        with open(args.manifest) as fh:
            expected = {ln.strip() for ln in fh if ln.strip()}
        conn = sqlite3.connect(f"file:{args.output}?mode=ro", uri=True)
        got = complete_scores(conn)
        conn.close()
        missing = expected - got
        if missing:
            print(f"INCOMPLETE: {len(missing)} of {len(expected)} manifest scores missing "
                  f"(e.g. {sorted(missing)[:5]})", file=sys.stderr)
            return 3
        print(f"complete: all {len(expected)} manifest scores ingested", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
