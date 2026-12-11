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
Panel scoring is vectorised with numpy: each biallelic site is stored once as an int8
effect-allele-dosage vector over samples, and a score's raw vector is accumulated as
`Σ wᵢ·dosageᵢ` across the whole panel at once (the per-sample Python loop was the ~10h
bottleneck). Results are identical to the scalar path (each biallelic site's three
genotypes are scored with the shared `_effect_dosage`; multi-allelic/indel panel sites are
scored per sample). Resumable (skip present (score, pop) rows unless --force).

--fill-eaf (with --population EUR --force): where the catalog gives no effect-allele
frequency (effect_allele_freq NULL — most rows), impute at the panel's own effect-allele
frequency instead of 0, and persist it into prs_models.panel_eaf (a separate column, so
the catalog's values are never touched and a later panel rebuild can refresh it) — the
genome precompute reads COALESCE(effect_allele_freq, panel_eaf), the same number (see
_accumulate / _persist_eaf / tools._prs_freq_expr). A --fill-eaf run rebuilds every
distribution and, on success, stamps prs_meta.distributions_version; the tool withholds
percentiles from distributions without the current stamp.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import multiprocessing as mp
import os
import shutil
import sqlite3
import subprocess
import sys
import tempfile
from contextlib import closing
from multiprocessing import shared_memory
from pathlib import Path

import numpy as np

from mcp_server.tools import (_effect_dosage, _gt_alleles, _prs_freq_expr,
                               _PRS_SCORING_VERSION)

SCRIPT_DIR = Path(__file__).resolve().parent
PRS_DB = str(SCRIPT_DIR / "data" / "prs.db")
_MAX_LATTICE = 1001  # downsample big panels to this many sorted breakpoints

# Set in the parent BEFORE the worker Pool is forked, so workers inherit it: the
# shared-memory raw-score accumulator + its lock + the score_id->row map. See
# build_parallel — workers add their partials in place here instead of shipping vectors.
_W: dict = {}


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


def _freq_sql(conn, fill_eaf: bool) -> str:
    """Imputation frequency column for the panel side. A --fill-eaf run recomputes the
    panel frequency, so it reads only the catalog's value; any other build reuses the
    stored panel_eaf, exactly as the genome precompute does."""
    return "effect_allele_freq" if fill_eaf else _prs_freq_expr(conn)


def load_models(prs_db: str, fill_eaf: bool = False) -> dict[str, dict]:
    """{score_id: {weight_type, variants: {(chrom,pos): (ea, oa, w, freq)}}}."""
    conn = sqlite3.connect(prs_db)
    conn.row_factory = sqlite3.Row
    out: dict[str, dict] = {}
    try:
        for r in conn.execute("SELECT score_id, weight_type FROM prs_scores"):
            out[r["score_id"]] = {"weight_type": r["weight_type"], "variants": {}}
        for r in conn.execute("SELECT score_id,chrom,pos,effect_allele,other_allele,"
                              f"weight,{_freq_sql(conn, fill_eaf)} AS effect_allele_freq "
                              "FROM prs_models"):
            s = out.get(r["score_id"])
            if s is not None:
                s["variants"][(_norm_chrom(str(r["chrom"])), int(r["pos"]))] = (
                    r["effect_allele"], r["other_allele"], r["weight"],
                    r["effect_allele_freq"])
    finally:
        conn.close()
    return out


def _parse_site(f: list[str], positions: set):
    """One split VCF data row -> ((chrom,pos),(ref,alt,kind,data)) or None when off-target.
    Shared by the streaming reader and the per-region parallel workers.
      - kind='bi' (biallelic SNP): data = int8 ALT-allele dosage per sample (0/1/2; -1
        missing) — built once so scoring is a vectorised accumulate.
      - kind='cx' (multi-allelic / indel): data = [gt per sample], scored per-sample."""
    chrom, pos = _norm_chrom(f[0]), int(f[1])
    if (chrom, pos) not in positions:
        return None
    ref, alt = f[3].upper(), f[4].upper()
    fmt = f[8].split(":")
    gi = fmt.index("GT") if "GT" in fmt else 0
    cells = f[9:]
    gts = cells if (len(fmt) == 1 and gi == 0) else \
        [s.split(":")[gi] if s else "./." for s in cells]
    if len(ref) == 1 and len(alt) == 1:
        # GT is 'a|b' / 'a/b' (3 ASCII bytes); count '1' (49) alleles, '.' (46)=missing
        u = np.array(gts, dtype="S3").view(np.uint8).reshape(len(gts), 3)
        ac = (u[:, 0] == 49).astype(np.int8) + (u[:, 2] == 49)
        ac[u[:, 0] == 46] = -1
        return (chrom, pos), (ref, alt, "bi", ac)
    return (chrom, pos), (ref, alt, "cx", list(gts))


def read_panel(vcf: str, positions: set) -> tuple[list[str], dict]:
    """Stream a VCF, keeping only rows at `positions`. Returns (samples, sites); see
    _parse_site for the per-site shape."""
    samples: list[str] = []
    sites: dict = {}
    with _open(vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = f[9:]
                continue
            parsed = _parse_site(f, positions)
            if parsed:
                sites[parsed[0]] = parsed[1]
    return samples, sites


def _bi_eff(ea, oa, ref, alt, altcount, imp):
    """Effect-allele dosage vector for a biallelic SNP from its ALT-dosage `altcount`
    (0/1/2; -1 missing), imputing `imp` for missing samples and for genotypes the shared
    `_effect_dosage` can't match. The site has only three genotypes, so each is scored once
    with `_effect_dosage` and mapped over the samples: every orientation (incl. a
    multi-allelic or missing other_allele) is vectorised and identical to the scalar path."""
    lut = [_effect_dosage(g, ea, oa, (ref, alt))[0]
           for g in ((ref, ref), (ref, alt), (alt, alt))]
    lut = np.array([imp if d is None else d for d in lut] + [imp], dtype=np.float64)
    return lut[np.where(altcount < 0, 3, altcount)]   # index 3 = missing -> imp


def _cx_eff(ea, oa, ref, alt, gts, imp):
    """Effect-allele dosage vector for a multi-allelic / indel site, per sample."""
    out = np.empty(len(gts), dtype=np.float64)
    for i, gt in enumerate(gts):
        al = _gt_alleles(gt, ref, alt)
        d = _effect_dosage(al, ea, oa, (ref, alt))[0] if (al and len(al) == 2) else None
        out[i] = imp if d is None else d
    return out


def _accumulate(variant_iter, weight_type: str, raw: np.ndarray, sites: dict,
                eaf: dict | None = None) -> np.ndarray:
    """Add Σ wᵢ·dosageᵢ into `raw` for `variant_iter` (yields (chrom,pos,ea,oa,w,freq)).
    A model site absent from the panel is mean-imputed for every sample (a uniform
    shift). Matches the scalar/query-time semantics exactly. Because scoring is additive
    over sites, partitioning the variants across workers and summing the partial `raw`
    vectors gives the same result (the basis for the parallel build).

    `eaf` (a dict; --fill-eaf): a row whose effect_allele_freq is NULL and whose site is in
    the panel is imputed at the PANEL's effect-allele frequency (mean matched dosage / 2)
    instead of 0, and that frequency is recorded in eaf[(chrom,pos,ea,oa)] so the caller
    can persist it to prs_models — query time then imputes the genome with the same
    number. Without `eaf`, NULL freq imputes 0 on both sides, as before."""
    israt = weight_type in ("OR", "HR")   # raw ratio -> log; log(OR)/log(HR) fall through
    for chrom, pos, ea, oa, w, freq in variant_iter:
        if israt:
            try:
                w = math.log(w)
            except (ValueError, TypeError):
                continue
        site = sites.get((chrom, pos))
        if site is None:                  # not in panel -> impute all samples
            raw += w * 2.0 * (freq or 0.0)
            continue
        sref, salt, kind, data = site
        eff = (_bi_eff(ea, oa, sref, salt, data, np.nan) if kind == "bi"
               else _cx_eff(ea, oa, sref, salt, data, np.nan))
        miss = np.isnan(eff)              # missing genotype or unmatchable call
        if freq is None and eaf is not None and not miss.all():
            freq = float(eff[~miss].mean()) / 2.0
            eaf[(chrom, pos, ea, oa)] = freq
        eff[miss] = 2.0 * (freq or 0.0)
        raw += w * eff
    return raw


_EAF_UPDATE = ("UPDATE prs_models SET panel_eaf=? WHERE chrom=? AND pos=? AND "
               "effect_allele=? AND other_allele IS ? AND effect_allele_freq IS NULL")


def _prepare_fill(conn) -> None:
    """Start of a --fill-eaf run: ensure prs_meta + the panel_eaf column, drop the
    version stamp (an interrupted run must not leave prs.db marked current), clear old
    panel_eaf values (a site no longer in the panel must not keep a stale frequency the
    genome side would impute with), and drop every distribution (all are rebuilt with
    the new frequencies; stale other-population rows would otherwise survive)."""
    conn.execute("CREATE TABLE IF NOT EXISTS prs_meta (key TEXT PRIMARY KEY, value TEXT)")
    conn.execute("DELETE FROM prs_meta WHERE key='distributions_version'")
    cols = {r[1] for r in conn.execute("PRAGMA table_info(prs_models)")}
    if "panel_eaf" not in cols:
        conn.execute("ALTER TABLE prs_models ADD COLUMN panel_eaf REAL")  # all NULL
    else:
        # Batched by rowid with a commit per batch: one UPDATE over ~800M rows would grow
        # the rollback journal to ~the table size (see the ref_allele backfill).
        hi = conn.execute("SELECT MAX(rowid) FROM prs_models").fetchone()[0] or 0
        for lo in range(0, hi + 1, 1_000_000):
            conn.execute("UPDATE prs_models SET panel_eaf=NULL WHERE rowid>=? AND rowid<? "
                         "AND panel_eaf IS NOT NULL", (lo, lo + 1_000_000))
            conn.commit()
    conn.execute("DELETE FROM prs_distributions")
    conn.commit()


def _stamp_current(conn, panel_name: str) -> None:
    """End of a successful --fill-eaf run: distributions + panel_eaf match this code."""
    conn.executemany("INSERT OR REPLACE INTO prs_meta VALUES (?,?)",
                     [("distributions_version", str(_PRS_SCORING_VERSION)),
                      ("distributions_panel", panel_name)])
    conn.commit()


def _persist_eaf(conn, rows) -> int:
    """Write panel effect-allele frequencies (rows of (eaf, chrom, pos, ea, oa)) into
    prs_models.panel_eaf for rows without a catalog frequency (catalog values untouched).
    Keyed on (chrom,pos) (idx_prs_models_pos) + the allele pair, so every score sharing
    the site and alleles gets the same number. Commits per batch, like the ref_allele
    backfill, so the rollback journal stays one batch big on a ~800M-row table."""
    n, batch = 0, []
    for r in rows:
        batch.append(r)
        if len(batch) >= 50_000:
            conn.executemany(_EAF_UPDATE, batch)
            conn.commit()
            n += len(batch)
            batch.clear()
    if batch:
        conn.executemany(_EAF_UPDATE, batch)
        n += len(batch)
    conn.commit()
    return n


def _score_panel(variants: dict, weight_type: str, n: int, sites: dict,
                 eaf: dict | None = None) -> np.ndarray:
    """Raw score per panel sample (length n) for one score, over its full variant set."""
    return _accumulate(((c, p, ea, oa, w, fr)
                        for (c, p), (ea, oa, w, fr) in variants.items()),
                       weight_type, np.zeros(n, dtype=np.float64), sites, eaf)


def _lattice(raws) -> list[float]:
    raws = np.sort(np.asarray(raws, dtype=np.float64))
    n = len(raws)
    if n <= _MAX_LATTICE:
        return [float(x) for x in raws]
    step = (n - 1) / (_MAX_LATTICE - 1)
    return [float(raws[round(i * step)]) for i in range(_MAX_LATTICE)]


def build(prs_db: str, vcf: str, samples_path: str, panel_name: str,
          min_n: int, force: bool, fill_eaf: bool = False) -> dict:
    if fill_eaf:
        with closing(sqlite3.connect(prs_db)) as c:
            _prepare_fill(c)
    models = load_models(prs_db, fill_eaf)
    sample_pop = load_samples(samples_path)
    positions = {p for m in models.values() for p in m["variants"]}
    panel_samples, sites = read_panel(vcf, positions)
    n = len(panel_samples)

    # Column indices of each superpopulation's samples — used to slice the panel-wide
    # raw-score vector into per-population distributions.
    pop_idx: dict[str, list[int]] = {}
    for i, name in enumerate(panel_samples):
        pop = sample_pop.get(name)
        if pop:
            pop_idx.setdefault(pop, []).append(i)
    pop_idx = {p: np.array(ix) for p, ix in pop_idx.items()}

    conn = sqlite3.connect(prs_db)
    conn.row_factory = sqlite3.Row

    # Record the reference allele at each panel site so query time can score an
    # uncalled genome site as homozygous-reference (same observation model as the
    # panel, which carries explicit 0|0 genotypes). Keyed on (chrom,pos), so it sets
    # ref_allele for every score that shares the site.
    conn.executemany(
        "UPDATE prs_models SET ref_allele=? WHERE chrom=? AND pos=?",
        [(ref, chrom, pos) for (chrom, pos), (ref, _alt, _k, _d) in sites.items()])
    conn.commit()
    existing = set()
    if not force:
        existing = {(r["score_id"], r["reference_population"]) for r in
                    conn.execute("SELECT score_id,reference_population FROM prs_distributions")}
    written = skipped = 0
    eaf = {} if fill_eaf else None
    try:
        for sid, m in models.items():
            raw = _score_panel(m["variants"], m["weight_type"], n, sites, eaf)
            for pop, idx in pop_idx.items():
                if len(idx) < min_n or (sid, pop) in existing:
                    skipped += 1
                    continue
                conn.execute(
                    "INSERT OR REPLACE INTO prs_distributions VALUES (?,?,?,?,?)",
                    (sid, pop, json.dumps(_lattice(raw[idx])), panel_name, len(idx)))
                written += 1
        conn.commit()
        if eaf:
            _persist_eaf(conn, ((f, c, p, ea, oa) for (c, p, ea, oa), f in eaf.items()))
        if fill_eaf:
            _stamp_current(conn, panel_name)
    finally:
        conn.close()
    return {"written": written, "skipped": skipped,
            "samples": len(panel_samples), "scores": len(models),
            "eaf_filled": len(eaf or ())}


def _ensure_indexed(vcf: str) -> bool:
    """Region reads need a bgzipped+indexed VCF. Create the index if missing. Returns
    False (caller falls back to the single-threaded stream) for a plain .vcf or if
    bcftools is unavailable."""
    if not vcf.endswith(".gz"):
        return False
    if os.path.exists(vcf + ".tbi") or os.path.exists(vcf + ".csi"):
        return True
    try:
        subprocess.run(["bcftools", "index", "-t", vcf], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except (OSError, subprocess.CalledProcessError):
        return False
    return os.path.exists(vcf + ".tbi") or os.path.exists(vcf + ".csi")


def _panel_samples(vcf: str) -> list[str]:
    out = subprocess.run(["bcftools", "query", "-l", vcf],
                         capture_output=True, text=True, check=True)
    return out.stdout.split()


def _subset_panel(vcf: str, samples_path: str, population: str) -> str:
    """Filter `vcf` to one superpopulation's samples (the `population` label in the
    *.panel TSV). The dominant build costs — panel parse and per-sample accumulate —
    scale with sample count, so dropping ~4/5 of a 1000G panel (EUR is 503 of 2504) is a
    ~5x speedup *and* less I/O (16 workers read a ~5x smaller file). Writes a derived
    bgzipped+indexed panel next to `vcf`, reused across runs (delete it to rebuild), and
    returns its path. The subset carries ONLY that population, so the unchanged pipeline
    naturally produces just that one distribution. Requires bcftools."""
    pop_of = load_samples(samples_path)
    keep = sorted(s for s, p in pop_of.items() if p == population)
    if not keep:
        raise SystemExit(f"ERROR: no samples with super_pop={population!r} in "
                         f"{samples_path} (have: {sorted(set(pop_of.values()))})")
    base = vcf[:-7] if vcf.endswith(".vcf.gz") else os.path.splitext(vcf)[0]
    out = f"{base}.{population}.vcf.gz"
    if os.path.exists(out) and (os.path.exists(out + ".tbi") or os.path.exists(out + ".csi")):
        print(f"reusing existing {population} panel subset: {out}", file=sys.stderr)
        return out
    print(f"subsetting panel to {len(keep)} {population} samples -> {out}", file=sys.stderr)
    sf = tempfile.NamedTemporaryFile("w", suffix=".samples", delete=False)
    try:
        sf.write("\n".join(keep) + "\n")
        sf.close()
        subprocess.run(["bcftools", "view", "-S", sf.name, "--force-samples", "-Oz",
                        "-o", out, vcf], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run(["bcftools", "index", "-t", out], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    finally:
        os.unlink(sf.name)
    return out


def _chunks(prs_db: str, target: int, max_per_chunk: int | None = None) -> list[tuple]:
    """Partition model positions into ~`target` contiguous (chrom, lo, hi) regions,
    balanced by variant count. Regions are non-overlapping and cover every model site,
    so each site is scored by exactly one worker (no double count, no gap). `max_per_chunk`
    additionally caps the variants in any one region; it only ever shrinks regions, so a
    worker's resident panel matrix (one int8 vector per site) stays bounded no matter how
    many variants the catalog holds (the OOM lever — see build_parallel)."""
    conn = sqlite3.connect(f"file:{prs_db}?mode=ro", uri=True)
    try:
        counts = dict(conn.execute("SELECT chrom, COUNT(*) FROM prs_models GROUP BY chrom"))
        total = sum(counts.values()) or 1
        per = max(1, total // max(1, target))
        if max_per_chunk:
            per = min(per, max_per_chunk)
        chunks = []
        for chrom, cnt in counts.items():
            if cnt <= per:
                lo, hi = conn.execute(
                    "SELECT MIN(pos), MAX(pos) FROM prs_models WHERE chrom=?",
                    (chrom,)).fetchone()
                chunks.append((chrom, lo, hi))
            else:  # split a dense chromosome into equal-count contiguous ranges
                pos = [p for (p,) in conn.execute(
                    "SELECT DISTINCT pos FROM prs_models WHERE chrom=? ORDER BY pos",
                    (chrom,))]
                size = math.ceil(len(pos) / math.ceil(len(pos) / per))
                for i in range(0, len(pos), size):
                    grp = pos[i:i + size]
                    chunks.append((chrom, grp[0], grp[-1]))
        return chunks
    finally:
        conn.close()


def _score_chunk(task):
    """Worker: score every score's variants in one genomic region against the panel and
    ADD each score's partial raw vector in place into the shared-memory accumulator
    (_W['arr'], one row per score) under _W['lock'] — so per-score vectors are never
    shipped back to the parent. (The old design returned {score_id: partial_vector} dicts
    the parent summed; at full-catalog scale that worker->parent traffic was regions x
    scores x samples — ~100MB per region at 5000 scores — the parent-side memory wall.
    Region sharding is kept, so each panel site is still parsed exactly once.) bcftools is
    restricted to the chunk's exact model sites (-T) and its stdout is streamed line by
    line, so only one VCF record is held in memory at a time. Returns the region's refmap
    [(ref, chrom, pos), ...] for the ref_allele backfill (the parent streams it to disk),
    and with fill_eaf the region's panel EAFs [(eaf, chrom, pos, ea, oa), ...] (see
    _accumulate) for the effect_allele_freq fill; else []."""
    prs_db, vcf, chrom, lo, hi, n, fill_eaf = task
    conn = sqlite3.connect(f"file:{prs_db}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        wtype = {r["score_id"]: r["weight_type"]
                 for r in conn.execute("SELECT score_id, weight_type FROM prs_scores")}
        byscore, positions = {}, set()
        for r in conn.execute(
                "SELECT score_id,chrom,pos,effect_allele,other_allele,weight,"
                f"{_freq_sql(conn, fill_eaf)} AS effect_allele_freq FROM prs_models "
                "WHERE chrom=? AND pos BETWEEN ? AND ?", (chrom, lo, hi)):
            key = (_norm_chrom(str(r["chrom"])), int(r["pos"]))
            byscore.setdefault(r["score_id"], []).append(
                (key[0], key[1], r["effect_allele"], r["other_allele"],
                 r["weight"], r["effect_allele_freq"]))
            positions.add(key)
    finally:
        conn.close()
    sites = {}
    if positions:
        # -T (targets file) makes bcftools emit only the chunk's model sites instead of
        # every panel variant in the span; -r still index-jumps to the region. The
        # targets chrom must match the VCF naming, so reuse the task chrom (same value
        # `-r` uses). bcftools streams -T, so list the positions sorted.
        tf = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
        try:
            for p in sorted(pos for (_c, pos) in positions):
                tf.write(f"{chrom}\t{p}\n")
            tf.close()
            proc = subprocess.Popen(
                ["bcftools", "view", "-H", "-r", f"{chrom}:{lo}-{hi}", "-T", tf.name, vcf],
                stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            for line in proc.stdout:
                parsed = _parse_site(line.rstrip("\r\n").split("\t"), positions)
                if parsed:
                    sites[parsed[0]] = parsed[1]
            proc.stdout.close()
            rc = proc.wait()
            if rc != 0:
                raise subprocess.CalledProcessError(rc, "bcftools view")
        finally:
            os.unlink(tf.name)
    refmap = [(d[0], c, p) for (c, p), d in sites.items()]
    # Sum each score's partial locally, then add into the shared matrix under the lock
    # (held only for the fast vector-adds, not the parse/score above). Concurrent regions
    # contribute to the same score row, so the add must be serialised.
    eaf = {} if fill_eaf else None
    local = {sid: _accumulate(iter(vs), wtype.get(sid), np.zeros(n), sites, eaf)
             for sid, vs in byscore.items()}
    arr, lock, sid_row = _W["arr"], _W["lock"], _W["sid_row"]
    with lock:
        for sid, vec in local.items():
            arr[sid_row[sid]] += vec
    return refmap, [(f, c, p, ea, oa) for (c, p, ea, oa), f in (eaf or {}).items()]


def build_parallel(prs_db: str, vcf: str, samples_path: str, panel_name: str,
                   min_n: int, force: bool, jobs: int, worker_mb: int = 256,
                   fill_eaf: bool = False) -> dict:
    """Same result as build(), fanned out across `jobs` worker processes by genomic
    region. Each worker parses+scores its region (the parse was the bottleneck) and adds
    its partials straight into a shared-memory raw-score matrix (scoring is additive over
    sites), so no per-score vectors cross the process boundary. The ref_allele backfill is
    streamed to a temp file, never held whole in RAM. Requires a region-readable
    (bgzipped+indexed) panel + bcftools and the fork start method (Linux)."""
    if fill_eaf:
        with closing(sqlite3.connect(prs_db)) as c:
            _prepare_fill(c)
    samples = _panel_samples(vcf)
    n = len(samples)
    sample_pop = load_samples(samples_path)
    pop_idx: dict[str, list[int]] = {}
    for i, name in enumerate(samples):
        pop = sample_pop.get(name)
        if pop:
            pop_idx.setdefault(pop, []).append(i)
    pop_idx = {p: np.array(ix) for p, ix in pop_idx.items()}

    # A worker holds one int8 vector of length n per model site in its region (the panel
    # matrix), PLUS that region's variant tuples (byscore) and numpy per-array overhead;
    # measured total RSS is ~4x the matrix alone (51K sites/worker -> ~134MB matrix but
    # ~540MB RSS on a 2504-sample panel). worker_mb is the int8-matrix budget; cap sites
    # per region to it so peak RSS ~= jobs * 4 * worker_mb, bounded regardless of catalog
    # size or sample count. The jobs*3-region default (~360K sites/worker) OOM'd a
    # 30GB/16-core box on this 7M-variant catalog; worker_mb=128 peaks at ~11GB.
    _RSS_FACTOR = 4  # empirical RSS / int8-matrix ratio (byscore + numpy overhead)
    max_per_chunk = max(20_000, (worker_mb << 20) // (n + 128))
    chunks = _chunks(prs_db, jobs * 3, max_per_chunk)
    print(f"  {len(chunks)} regions, <= {max_per_chunk} sites each "
          f"(~{jobs * _RSS_FACTOR * max_per_chunk * (n + 128) >> 20} MB est. peak RSS at "
          f"{jobs} workers)", file=sys.stderr)
    conn0 = sqlite3.connect(f"file:{prs_db}?mode=ro", uri=True)
    all_ids = [r[0] for r in conn0.execute("SELECT score_id FROM prs_scores")]
    conn0.close()
    n_scores = len(all_ids)
    sid_row = {sid: i for i, sid in enumerate(all_ids)}

    # Workers accumulate every score's partial raw vector in place into ONE shared-memory
    # matrix (n_scores x n) instead of returning {sid: vector} dicts the parent sums.
    # Region sharding still reads each panel site once. fork: workers inherit `_W` (set
    # below) and the mmap, so nothing is pickled. raw_total stays bounded at n_scores*n*8
    # (~100MB at 5000 scores), independent of region count.
    global _W
    ctx = mp.get_context("fork")
    shm = shared_memory.SharedMemory(create=True, size=n_scores * n * 8)
    refmap_path = tempfile.NamedTemporaryFile(suffix=".refmap", delete=False).name
    eafmap_path = tempfile.NamedTemporaryFile(suffix=".eafmap", delete=False).name
    try:
        arr = np.ndarray((n_scores, n), dtype=np.float64, buffer=shm.buf)
        arr[:] = 0.0
        _W = {"arr": arr, "lock": ctx.Lock(), "sid_row": sid_row}
        tasks = [(prs_db, vcf, c, lo, hi, n, fill_eaf) for (c, lo, hi) in chunks]
        # imap_unordered: results stream as workers finish (no in-order buffering), and
        # accumulation order doesn't matter — the parent only collects each region's
        # refmap, which it streams to disk (~40M sites at full catalog would be ~4GB if
        # held in RAM as the old refmap_all list did).
        with open(refmap_path, "w") as rf, open(eafmap_path, "w") as ef, \
                ctx.Pool(jobs) as pool:
            for i, (refmap, eafmap) in enumerate(
                    pool.imap_unordered(_score_chunk, tasks), 1):
                for ref, c, p in refmap:
                    rf.write(f"{ref}\t{c}\t{p}\n")
                for row in eafmap:            # json: other_allele may be None
                    ef.write(json.dumps(row) + "\n")
                print(f"  scored region {i}/{len(tasks)}", file=sys.stderr, flush=True)
        raw_total = arr.copy()  # detach before the shared block is freed
    finally:
        _W = {}
        del arr  # release the buffer export so shm.close() doesn't BufferError
        shm.close()
        shm.unlink()

    conn = sqlite3.connect(prs_db)
    conn.row_factory = sqlite3.Row
    # Stream the refmap temp file -> ref_allele UPDATEs, committing EACH batch. The commit
    # must be per-batch: this UPDATE touches ~every model row whose position is in the
    # panel (most of them), so a single transaction's rollback journal grows to ~the table
    # size (~15GB on the 2,173-score catalog) and fills the disk. Per-batch commits keep
    # the journal bounded to one batch.
    with open(refmap_path) as rf:
        batch = []
        for line in rf:
            ref, c, p = line.rstrip("\n").split("\t")
            batch.append((ref, c, int(p)))
            if len(batch) >= 50_000:
                conn.executemany("UPDATE prs_models SET ref_allele=? WHERE chrom=? AND pos=?",
                                 batch)
                conn.commit()
                batch.clear()
        if batch:
            conn.executemany("UPDATE prs_models SET ref_allele=? WHERE chrom=? AND pos=?",
                             batch)
    conn.commit()
    os.unlink(refmap_path)
    with open(eafmap_path) as ef:
        n_eaf = _persist_eaf(conn, (tuple(json.loads(line)) for line in ef))
    os.unlink(eafmap_path)

    existing = set()
    if not force:
        existing = {(r["score_id"], r["reference_population"]) for r in
                    conn.execute("SELECT score_id,reference_population FROM prs_distributions")}
    written = skipped = 0
    try:
        for sid in all_ids:
            raw = raw_total[sid_row[sid]]
            for pop, idx in pop_idx.items():
                if len(idx) < min_n or (sid, pop) in existing:
                    skipped += 1
                    continue
                conn.execute(
                    "INSERT OR REPLACE INTO prs_distributions VALUES (?,?,?,?,?)",
                    (sid, pop, json.dumps(_lattice(raw[idx])), panel_name, len(idx)))
                written += 1
        conn.commit()
        if fill_eaf:
            _stamp_current(conn, panel_name)
    finally:
        conn.close()
    return {"written": written, "skipped": skipped, "samples": n, "scores": n_scores,
            "eaf_filled": n_eaf}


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
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1,
                    help="parallel worker processes (default: all cores). 1 = single "
                         "stream. >1 needs a bgzipped+indexed panel + bcftools.")
    ap.add_argument("--worker-mb", type=int, default=128,
                    help="per-worker int8 panel-matrix budget (MB); caps sites per region. "
                         "Real peak RSS is ~4x this x jobs (byscore + numpy overhead), so "
                         "size conservatively. Lower it if the build OOMs.")
    ap.add_argument("--population",
                    help="restrict the reference panel to ONE superpopulation (e.g. EUR) "
                         "from the --samples *.panel before scoring (~5x fewer samples -> "
                         "~5x faster). Builds only that population's distribution. Needs "
                         "bcftools; the subset panel is cached next to --panel.")
    ap.add_argument("--fill-eaf", action="store_true",
                    help="where prs_models.effect_allele_freq is NULL and the site is in "
                         "the panel, impute missing genotypes at the panel's effect-allele "
                         "frequency (not 0) AND persist it into prs_models.panel_eaf, so "
                         "the genome precompute uses the same number; rebuilds every "
                         "distribution and stamps prs_meta (percentiles are served only "
                         "from stamped distributions). Requires --population (EUR) and "
                         "--force. Served genomes re-precompute automatically.")
    args = ap.parse_args(argv)
    if args.fill_eaf and not (args.population and args.force):
        # The frequency must come from one population's panel, and every distribution
        # must be rebuilt with it, or the panel and query-time imputation disagree.
        print("ERROR: --fill-eaf needs --population (e.g. EUR) and --force",
              file=sys.stderr)
        return 2

    if not os.path.exists(args.prs_db):
        print(f"ERROR: prs-db not found: {args.prs_db} (run build_prs_models.py first)",
              file=sys.stderr)
        return 2
    for p in (args.panel, args.samples):
        if not os.path.exists(p):
            print(f"ERROR: not found: {p}", file=sys.stderr)
            return 2
    if args.population:
        if not shutil.which("bcftools"):
            print("ERROR: --population needs bcftools to subset the panel", file=sys.stderr)
            return 2
        args.panel = _subset_panel(args.panel, args.samples, args.population)
    if args.jobs > 1 and _ensure_indexed(args.panel):
        print(f"scoring panel with {args.jobs} workers", file=sys.stderr)
        c = build_parallel(args.prs_db, args.panel, args.samples, args.panel_name,
                           args.min_n, args.force, args.jobs, args.worker_mb,
                           args.fill_eaf)
    else:
        if args.jobs > 1:
            print("note: panel not bgzipped/indexable (or bcftools missing); "
                  "falling back to single-threaded", file=sys.stderr)
        c = build(args.prs_db, args.panel, args.samples, args.panel_name,
                  args.min_n, args.force, args.fill_eaf)
    print(f"distributions: {c['written']} written, {c['skipped']} skipped "
          f"({c['scores']} scores x {c['samples']} panel samples)", file=sys.stderr)
    if args.fill_eaf:
        print(f"panel_eaf filled from the panel at {c['eaf_filled']} (site, allele) keys; "
              f"prs_meta stamped v{_PRS_SCORING_VERSION}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
