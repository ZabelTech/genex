#!/usr/bin/env python3
"""Build data/prs_performance.db: the PGS Catalog's published evaluations of each score
(api-upgrades spec 1.3), one row per evaluation (PPM), read by `polygenic_scores` to fill
`RiskFactor.validation` and to keep a score from earning grade B for an ancestry it was never
evaluated in. A separate small file, never a table in prs.db: any write to prs.db changes its
`catalog_sig` and invalidates every genome's precompute.

Inputs are three PGS Catalog bulk metadata CSVs (public; downloading is a manual step from
https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/):
  pgs_all_metadata_performance_metrics.csv     (--metrics)
  pgs_all_metadata_evaluation_sample_sets.csv  (--samples)
  pgs_all_metadata_scores.csv                  (--scores)
or one --src-dir holding all three under those names.

  build_prs_performance.py --src-dir DIR [--out data/prs_performance.db]

Idempotent: built in a temp file beside --out, then renamed over it. Exit codes: 0 built;
1 runtime failure (unreadable or malformed input, missing column; an existing output is left
in place); 2 usage error (bad arguments, missing input file).

Attribution: PGS Catalog, Lambert et al., Nat Genet 2024, doi:10.1038/s41588-024-01937-x.
Stdlib only apart from `mcp_server.config` for the default --out path.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import os
import re
import sqlite3
import sys
import tempfile
from datetime import date
from typing import NamedTuple

from mcp_server import config

CITATION = ("Lambert, Wingfield et al., Enhancing the Polygenic Score Catalog with tools for "
            "score calculation and ancestry normalization, Nature Genetics 2024, "
            "doi:10.1038/s41588-024-01937-x")

DDL = """
CREATE TABLE prs_performance (
  ppm_id TEXT PRIMARY KEY, score_id TEXT NOT NULL, pgp_id TEXT, pmid TEXT,
  external INTEGER NOT NULL,       -- 1 when pgp_id differs from the score's development PGP
  ancestry TEXT,                   -- broad categories verbatim, '|'-joined
  superpop TEXT,                   -- EUR/EAS/SAS/AFR/AMR when ALL categories map to one, else NULL
  n_individuals INTEGER,
  metric TEXT, estimate REAL, ci_lower REAL, ci_upper REAL);
CREATE INDEX idx_prs_performance_score ON prs_performance(score_id);
CREATE TABLE prs_performance_meta (key TEXT PRIMARY KEY, value TEXT);
"""

FILES = {"metrics": "pgs_all_metadata_performance_metrics.csv",
         "samples": "pgs_all_metadata_evaluation_sample_sets.csv",
         "scores": "pgs_all_metadata_scores.csv"}

# Required columns per input (header text as the Catalog prints it).
_M = {"ppm": "PGS Performance Metric (PPM) ID", "score": "Evaluated Score",
      "pss": "PGS Sample Set (PSS)", "pgp": "PGS Publication (PGP) ID",
      "pmid": "Publication (PMID)", "hr": "Hazard Ratio (HR)", "or": "Odds Ratio (OR)",
      "beta": "Beta",
      "auroc": "Area Under the Receiver-Operating Characteristic Curve (AUROC)",
      "cindex": "Concordance Statistic (C-index)", "other": "Other Metric(s)"}
_S = {"pss": "PGS Sample Set (PSS)", "n": "Number of Individuals",
      "anc": "Broad Ancestry Category"}
_P = {"score": "Polygenic Score (PGS) ID", "pgp": "PGS Publication (PGP) ID"}

# D6: conservative mapping, only unambiguous Catalog categories.
_SUPERPOP = {"European": "EUR", "East Asian": "EAS", "South Asian": "SAS",
             "African unspecified": "AFR", "African American or Afro-Caribbean": "AFR",
             "Sub-Saharan African": "AFR", "Hispanic or Latin American": "AMR"}
_GME = "Greater Middle Eastern (Middle Eastern, North African or Persian)"

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
_STD_RE = re.compile(rf"^\s*({_NUM})\s*(?:\[\s*({_NUM})\s*,\s*({_NUM})\s*\]|\(\s*{_NUM}\s*\))?\s*$")
_PAIR_RE = re.compile(
    rf"(?P<name>(?:[^=]|(?<=[<>])=)+?)\s*(?<![<>])=\s*(?P<est>{_NUM})"
    rf"(?:\s*\[\s*(?P<lo>{_NUM})\s*,\s*(?P<hi>{_NUM})\s*\]|\s*\(\s*{_NUM}\s*\))?\s*(?:,\s*|$)")
_R2_RE = re.compile(r"(?<![A-Za-z])R(?:2|²)", re.I)


class InputError(Exception):
    """Unreadable or malformed input (exit 1)."""


def split_ancestry(cell: str | None) -> list[str]:
    """Broad Ancestry Category cell -> categories. Split on ', ' except inside the one
    Catalog category that itself contains commas."""
    cell = (cell or "").strip()
    if not cell:
        return []
    protected = cell.replace(_GME, "\0")
    out = [p.strip() for p in protected.split(", ")]
    return [(_GME if p == "\0" else p) for p in out if p]


def superpop_of(categories: list[str]) -> str | None:
    """The one superpopulation every category maps to, else None (mixed or unmapped)."""
    codes = {_SUPERPOP.get(c) for c in categories}
    if len(codes) == 1 and None not in codes:
        return codes.pop()
    return None


def _to_float(s: str | None) -> float | None:
    if s is None:
        return None
    try:
        return float(s)
    except ValueError:
        return None


def parse_standard(cell: str | None) -> tuple[float, float | None, float | None] | None:
    """'est [lo,hi]' -> (est, lo, hi); 'est (se)' -> (est, None, None); else None."""
    m = _STD_RE.match(cell or "")
    if not m:
        return None
    return float(m.group(1)), _to_float(m.group(2)), _to_float(m.group(3))


def parse_other(cell: str | None) -> list[tuple[str, float, float | None, float | None]]:
    """'name = number[ [lo, hi]| (se)][, name = number...]' -> [(name, est, lo, hi)] in
    listed order. Names may contain commas; an unparsable pair is skipped up to the next ', '."""
    out, pos, cell = [], 0, (cell or "").strip()
    while pos < len(cell):
        m = _PAIR_RE.match(cell, pos)
        if m:
            out.append((m.group("name").strip(), float(m.group("est")),
                        _to_float(m.group("lo")), _to_float(m.group("hi"))))
            pos = m.end()
            continue
        nxt = cell.find(", ", pos)
        if nxt < 0:
            break
        pos = nxt + 2
    return out


_CsvRow = dict[str, str | None]


def headline_metric(
    row: _CsvRow,
) -> tuple[str | None, float | None, float | None, float | None]:
    """(label, estimate, lo, hi) of the row's headline metric, or (None,)*4. Order: AUROC,
    C-index, first R2-type pair in Other Metric(s), OR, HR, Beta."""
    for label, col in (("AUROC", _M["auroc"]), ("C-index", _M["cindex"])):
        p = parse_standard(row.get(col, ""))
        if p:
            return (label, *p)
    for name, est, lo, hi in parse_other(row.get(_M["other"], "")):
        if _R2_RE.search(name):
            return (name, est, lo, hi)
    for label, col in (("OR", _M["or"]), ("HR", _M["hr"]), ("Beta", _M["beta"])):
        p = parse_standard(row.get(col, ""))
        if p:
            return (label, *p)
    return (None, None, None, None)


def _read_csv(path: str, required: dict[str, str]) -> list[_CsvRow]:
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            rd = csv.DictReader(fh)
            missing = [c for c in required.values() if c not in (rd.fieldnames or [])]
            if missing:
                raise InputError(f"{os.path.basename(path)}: missing column(s) {missing}")
            # DictReader yields None for short rows and groups surplus cells
            # under a None key. Only the named columns participate.
            return [{col: row[col] for col in required.values()} for row in rd]
    except (OSError, UnicodeDecodeError, csv.Error) as e:
        raise InputError(f"{path}: {e}") from e


def _sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class _SampleSet(NamedTuple):
    individuals: int | None
    categories: list[str]


def _sample_sets(rows: list[_CsvRow]) -> dict[str, _SampleSet]:
    """PSS -> (n_individuals | None, [categories in first-seen order]). A PSS spanning
    several rows sums Number of Individuals and unions the categories."""
    out: dict[str, tuple[float | None, list[str]]] = {}
    for r in rows:
        pss = (r[_S["pss"]] or "").strip()
        if not pss:
            continue
        n, cats = out.setdefault(pss, (None, []))
        v = _to_float(r[_S["n"]])
        if v is not None:
            out[pss] = (n or 0.0) + v, cats
        for c in split_ancestry(r[_S["anc"]]):
            if c not in cats:
                cats.append(c)
    return {k: _SampleSet(None if n is None else int(round(n)), cats)
            for k, (n, cats) in out.items()}


class _Evaluation(NamedTuple):
    ppm: str
    sid: str
    publication: str | None
    pmid: str | None
    external: int
    ancestry: str | None
    superpop: str | None
    individuals: int | None
    metric: str | None
    estimate: float | None
    lower: float | None
    upper: float | None


def build(metrics_path: str, samples_path: str, scores_path: str, out_path: str) -> dict[str, int]:
    """Build the catalog at out_path atomically; returns the counts. Raises InputError."""
    metrics = _read_csv(metrics_path, _M)
    samples = _sample_sets(_read_csv(samples_path, _S))
    dev_pgp = {}
    for r in _read_csv(scores_path, _P):
        dev_pgp[(r[_P["score"]] or "").strip()] = (r[_P["pgp"]] or "").strip()

    out_dir = os.path.dirname(os.path.abspath(out_path))
    os.makedirs(out_dir, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix=".prs_performance.", suffix=".tmp", dir=out_dir)
    os.close(fd)
    try:
        conn = sqlite3.connect(tmp)
        try:
            conn.executescript(DDL)
            n_null_metric = n_null_sp = 0
            scores = set()
            rows = []
            for r in metrics:
                sid = (r[_M["score"]] or "").strip()
                ppm = (r[_M["ppm"]] or "").strip()
                if not sid or not ppm:
                    continue
                pgp = (r[_M["pgp"]] or "").strip() or None
                dev = dev_pgp.get(sid) or None
                external = 1 if (pgp and dev and pgp != dev) else 0
                n, cats = samples.get((r[_M["pss"]] or "").strip(), (None, []))
                sp = superpop_of(cats)
                label, est, lo, hi = headline_metric(r)
                n_null_metric += label is None
                n_null_sp += sp is None
                scores.add(sid)
                pmid = (r[_M["pmid"]] or "").strip() or None
                rows.append(_Evaluation(ppm, sid, pgp, pmid, external, "|".join(cats) or None,
                                        sp, n, label, est, lo, hi))
            conn.executemany("INSERT INTO prs_performance VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                             rows)
            meta = {"built": date.today().isoformat(), "citation": CITATION,
                    "source": "PGS Catalog bulk metadata "
                              "(https://ftp.ebi.ac.uk/pub/databases/spot/pgs/metadata/)"}
            for key, p in (("metrics", metrics_path), ("samples", samples_path),
                           ("scores", scores_path)):
                meta[f"{key}_file"] = os.path.basename(p)
                meta[f"{key}_sha256"] = _sha256(p)
            conn.executemany("INSERT INTO prs_performance_meta VALUES (?,?)", meta.items())
            conn.commit()
        finally:
            conn.close()
        os.chmod(tmp, 0o644)   # mkstemp gives 0600; the app runs as another user
        os.replace(tmp, out_path)
    except (sqlite3.Error, OSError, InputError) as e:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise InputError(str(e)) from e
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise
    return {"input_rows": len(metrics), "rows_written": len(rows),
            "null_metric": n_null_metric, "null_superpop": n_null_sp,
            "distinct_scores": len(scores), "external": sum(1 for x in rows if x.external),
            "bytes": os.path.getsize(out_path)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src-dir", help="directory holding the three PGS Catalog CSVs")
    ap.add_argument("--metrics", help=FILES["metrics"])
    ap.add_argument("--samples", help=FILES["samples"])
    ap.add_argument("--scores", help=FILES["scores"])
    ap.add_argument("--out", help="output file (default: config prs_performance path)")
    args = ap.parse_args(argv)   # argparse exits 2 on bad arguments

    paths = {}
    for key in FILES:
        p = getattr(args, key) or (os.path.join(args.src_dir, FILES[key]) if args.src_dir
                                   else None)
        if not p:
            print(f"need --{key} or --src-dir", file=sys.stderr)
            return 2
        if not os.path.isfile(p):
            print(f"input file not found: {p}", file=sys.stderr)
            return 2
        paths[key] = p
    out = args.out or config.prs_performance_db_path()
    try:
        c = build(paths["metrics"], paths["samples"], paths["scores"], out)
    except InputError as e:
        print(f"build failed: {e}", file=sys.stderr)
        return 1
    print(f"input rows: {c['input_rows']}")
    print(f"rows written: {c['rows_written']} ({c['distinct_scores']} distinct scores, "
          f"{c['external']} external)")
    print(f"rows with NULL metric: {c['null_metric']}")
    print(f"rows with NULL superpop: {c['null_superpop']}")
    print(f"wrote {out} ({c['bytes']} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
