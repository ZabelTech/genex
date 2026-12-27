"""Build the prs_distributions table — the percentile reference for polygenic_scores
([[prs-scoring]]).

Scores a public 1000 Genomes GRCh37 panel with every ingested PGS model, grouped by
superpopulation, and stores a sorted raw-score lattice per (score_id, reference_population)
so query time can map a raw score -> percentile by binary search. Panel samples missing a
model variant are **mean-imputed** identically to query time (2*effect_allele_freq), so
the user and the panel are scored on the same variant set.

Reads `data/prs.db` (built by build_prs_models.py), a panel VCF (optionally gzipped) and
its sample->superpopulation map (the 1000G `*.panel` TSV: sample, pop, super_pop, ...).
Uses the shared dosage and imputation rules from mcp_server.scoring and prs_store.
Panel scoring is vectorised with numpy: each biallelic site is stored once as an int8
effect-allele-dosage vector over samples, and a score's raw vector is accumulated as
`Σ wᵢ·dosageᵢ` across the whole panel at once (the per-sample Python loop was the ~10h
bottleneck). Biallelic genotypes use the shared `effect_dosage`; multi-allelic and
indel panel sites are scored per sample. Partition-dependent binary64 sums can differ. Resumable (skip present (score, pop) rows unless --force).

--fill-eaf (with --population EUR --force): where the catalog gives no effect-allele
frequency (effect_allele_freq NULL — most rows), impute at the panel's own effect-allele
frequency instead of 0, and persist it into prs_models.panel_eaf (a separate column, so
the catalog's values are never touched and a later panel rebuild can refresh it) — the
genome precompute reads COALESCE(effect_allele_freq, panel_eaf), the same number (see
_accumulate / _persist_eaf / prs_store.freq_expr). A --fill-eaf run rebuilds every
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
from collections.abc import Iterable, Iterator, Sequence
from contextlib import closing
from multiprocessing import shared_memory
from pathlib import Path
from typing import TYPE_CHECKING, IO, Literal, NamedTuple, TypedDict

import numpy as np
from numpy.typing import NDArray

from mcp_server import scoring
from mcp_server.config import catalog_sig
from mcp_server.coverage import chrom_aliases, chrom_key
from mcp_server.genotypes import gt_alleles
from mcp_server.prs_store import catalog_version, freq_expr
from mcp_server.scoring import effect_dosage, split_dosage
from mcp_server.score_stability import FEW_TERMS, lattice_indices, MAX_LATTICE, SPREAD

if TYPE_CHECKING:
    from multiprocessing.synchronize import Lock

SCRIPT_DIR = Path(__file__).resolve().parent
PRS_DB = str(SCRIPT_DIR / "data" / "prs.db")
_MAX_LATTICE = MAX_LATTICE

_Position = tuple[str, int]
_AlleleKey = tuple[str, int, str, str | None]
_PanelRecord = (tuple[str, str, Literal["bi"], NDArray[np.int8]]
                | tuple[str, str, Literal["cx"], list[str]])
_Site = _PanelRecord | tuple[None, None, Literal["split"], list[_PanelRecord]]
_Sites = dict[_Position, _Site]
_Frequencies = dict[_AlleleKey, float]
_References = dict[_AlleleKey, str | None]
_FrequencyRow = tuple[float, *_AlleleKey]
_ReferenceRow = tuple[str | None, *_AlleleKey]
_Region = tuple[str, int, int]
_ChunkTask = tuple[str, str, *_Region, int, bool]


class _Term(NamedTuple):
    chrom: str
    pos: int
    effect: str
    other: str | None
    weight: float
    frequency: float | None


class _Model(TypedDict):
    weight_type: str | None
    variants: list[_Term]


class _PanelScores(NamedTuple):
    values: NDArray[np.float64]        # raw, lowest, highest and unread variance per sample
    missing: NDArray[np.uint32]        # unread rows per sample


class _Worker(TypedDict):
    missing: NDArray[np.uint32]
    arr: NDArray[np.float64]
    lock: Lock
    samples: list[str]
    sid_row: dict[str, int]


# Set in the parent BEFORE the worker Pool is forked, so workers inherit it: the
# shared-memory raw-score accumulator + its lock + the score_id->row map. See
# build_parallel — workers add their partials in place here instead of shipping vectors.
_W: _Worker | None = None


def _open(path: str) -> IO[str]:
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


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
                if f[si] in out and out[f[si]] != f[pi]:
                    raise ValueError(f"conflicting populations for panel sample {f[si]}")
                out[f[si]] = f[pi]
    return out


def _freq_sql(conn: sqlite3.Connection, fill_eaf: bool) -> str:
    """Imputation frequency column for the panel side. A --fill-eaf run recomputes the
    panel frequency, so it reads only the catalog's value; any other build reuses the
    stored panel_eaf, exactly as the genome precompute does."""
    return "effect_allele_freq" if fill_eaf else freq_expr(conn)


def load_models(prs_db: str, fill_eaf: bool = False) -> dict[str, _Model]:
    """Keep every stored weight, even where contig spellings share a lookup key."""
    conn = sqlite3.connect(prs_db)
    conn.row_factory = sqlite3.Row
    out: dict[str, _Model] = {}
    try:
        for r in conn.execute("SELECT score_id, weight_type FROM prs_scores"):
            out[r["score_id"]] = {"weight_type": r["weight_type"], "variants": []}
        for r in conn.execute("SELECT score_id,chrom,pos,effect_allele,other_allele,"
                              f"weight,{_freq_sql(conn, fill_eaf)} AS effect_allele_freq "
                              "FROM prs_models ORDER BY score_id,chrom,pos,rowid"):
            s = out.get(r["score_id"])
            if s is not None:
                s["variants"].append(_Term(*r[1:]))
    finally:
        conn.close()
    return out


def _parse_site(
    f: list[str], positions: set[_Position], n_samples: int | None = None,
) -> tuple[_Position, _PanelRecord] | None:
    """One split VCF data row -> ((chrom,pos),(ref,alt,kind,data)) or None when off-target.
    Shared by the streaming reader and the per-region parallel workers.
      - kind='bi' (biallelic SNP): data = int8 ALT-allele dosage per sample (0/1/2; -1
        missing) — built once so scoring is a vectorised accumulate.
      - kind='cx' (multi-allelic / indel): data = [gt per sample], scored per-sample."""
    chrom, pos = chrom_key(f[0]), int(f[1])
    if (chrom, pos) not in positions:
        return None
    ref, alt = f[3].upper(), f[4].upper()
    fmt = f[8].split(":")
    cells = f[9:]
    if n_samples is not None and len(cells) != n_samples:
        raise ValueError(f"panel sample count mismatch at {chrom}:{pos}")
    if fmt == ["GT"]:
        gts = cells
    elif "GT" in fmt:
        gi = fmt.index("GT")
        gts = [values[gi] if len(values) > gi else "./."
               for values in (s.split(":") for s in cells)]
    else:
        gts = ["./."] * len(cells)
    if len(ref) == 1 and len(alt) == 1:
        # Only the eight exact diploid genotypes are valid. A fourth byte
        # detects extra alleles which a three-byte dtype would silently drop.
        u = np.array(gts, dtype="S4").view(np.uint8).reshape(len(gts), 4)
        valid = (((u[:, 0] == 48) | (u[:, 0] == 49))
                 & ((u[:, 2] == 48) | (u[:, 2] == 49))
                 & ((u[:, 1] == 47) | (u[:, 1] == 124)) & (u[:, 3] == 0))
        ac = (u[:, 0] == 49).astype(np.int8) + (u[:, 2] == 49)
        ac[~valid] = -1
        return (chrom, pos), (ref, alt, "bi", ac)
    return (chrom, pos), (ref, alt, "cx", gts)


def _add_site(sites: _Sites, parsed: tuple[_Position, _PanelRecord]) -> None:
    """Retain co-located records for per-sample resolution instead of last row wins."""
    key, row = parsed
    prior = sites.get(key)
    if prior is None:
        sites[key] = row
        return
    records = prior[3] if prior[2] == "split" else [prior]
    records.append(row)
    sites[key] = (None, None, "split", records)


def _panel_calls(
    records: list[_PanelRecord], i: int,
) -> Iterator[tuple[str, str, Sequence[str] | None]]:
    for record in records:
        ref, alt = record[0], record[1]
        alleles: Sequence[str] | None
        if record[2] == "bi":
            alleles = ((ref, ref), (ref, alt), (alt, alt), None)[int(record[3][i])]
        else:
            alleles = gt_alleles(record[3][i], ref, alt)
        yield ref, alt, alleles


def read_panel(vcf: str, positions: set[_Position]) -> tuple[list[str], _Sites]:
    """Stream a VCF, keeping only rows at `positions`. Returns (samples, sites); see
    _parse_site for the per-site shape."""
    samples: list[str] = []
    sites: _Sites = {}
    with _open(vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                if samples:
                    raise ValueError("repeated panel sample header")
                samples = f[9:]
                continue
            if not samples:
                raise ValueError("missing panel sample header")
            parsed = _parse_site(f, positions, len(samples))
            if parsed:
                _add_site(sites, parsed)
    return samples, sites


def _bi_eff(ea: str, oa: str | None, ref: str, alt: str,
            altcount: NDArray[np.int8], imp: float) -> NDArray[np.float64]:
    """Effect-allele dosage vector for a biallelic SNP from its ALT-dosage `altcount`
    (0/1/2; -1 missing), imputing `imp` for missing samples and for genotypes the shared
    `effect_dosage` can't match. The site has only three genotypes, so each is scored once
    with `effect_dosage` and mapped over the samples: every orientation (incl. a
    multi-allelic or missing other_allele) is vectorised and identical to the scalar path."""
    dosages = [effect_dosage(g, ea, oa, (ref, alt))[0]
               for g in ((ref, ref), (ref, alt), (alt, alt))]
    lut = np.array([imp if d is None else d for d in dosages] + [imp], dtype=np.float64)
    return lut[np.where(altcount < 0, 3, altcount)]   # index 3 = missing -> imp


def _cx_eff(ea: str, oa: str | None, ref: str, alt: str,
            gts: list[str], imp: float) -> NDArray[np.float64]:
    """Effect-allele dosage vector for a multi-allelic / indel site, per sample."""
    out = np.empty(len(gts), dtype=np.float64)
    for i, gt in enumerate(gts):
        al = gt_alleles(gt, ref, alt)
        d = effect_dosage(al, ea, oa, (ref, alt))[0] if (al and len(al) == 2) else None
        out[i] = imp if d is None else d
    return out


def _model_ref(site: _Site, ea: str, oa: str | None) -> str | None:
    """Only backfill a reference this model could score as a diploid 0/0.

    For instance, an anchored deletion carries no reference evidence for
    a co-located SNV. Split records may supply different REFs by record kind.
    """
    records = site[3] if site[2] == "split" else (site,)
    matched = {ref for ref, alt, _, _ in records
               if effect_dosage((ref, ref), ea, oa, (ref, alt))[0] is not None}
    return matched.pop() if len(matched) == 1 else None


def _accumulate(variant_iter: Iterable[_Term], weight_type: str | None,
                raw: NDArray[np.float64], sites: _Sites, eaf: _Frequencies | None = None,
                refs: _References | None = None,
                bounds: NDArray[np.float64] | None = None,
                missing: NDArray[np.uint32] | None = None,
                ) -> NDArray[np.float64]:
    """Add Σ wᵢ·dosageᵢ into `raw` for `variant_iter` (yields (chrom,pos,ea,oa,w,freq)).
    A model site absent from the panel is mean-imputed for every sample (a uniform
    shift). Matches the scalar/query-time semantics exactly. Because scoring is additive
    over sites, partitioning is algebraically equivalent. Binary64 partial sums can
    differ across partitions. The exact pilot is separate from this native kernel.

    `eaf` (a dict; --fill-eaf): a row whose effect_allele_freq is NULL and whose site is in
    the panel is imputed at the PANEL's effect-allele frequency (mean matched dosage / 2)
    instead of 0, and that frequency is recorded in eaf[(chrom,pos,ea,oa)] so the caller
    can persist it to prs_models — query time then imputes the genome with the same
    number. A row that no sample can be scored on then adds nothing here nor for the
    genome (score_evidence, `compared`). The rows that both have stay complete.
    Without `eaf`, NULL freq imputes 0 on both sides, as before.

    `bounds` collects the lowest and highest sum and the unread variance per sample,
    `missing` the number of unread rows."""
    israt = weight_type in ("OR", "HR")   # raw ratio -> log; log(OR)/log(HR) fall through
    for chrom, pos, ea, oa, w, freq in variant_iter:
        if israt:
            try:
                w = math.log(w)
            except (ValueError, TypeError):
                if missing is not None:
                    missing += 1
                continue
        site = sites.get((chrom_key(chrom), pos))
        key = (chrom, pos, ea, oa)
        if site is not None and refs is not None and key not in refs:
            refs[key] = _model_ref(site, ea, oa)
        if site is None:                  # not in panel -> impute all samples
            eff = np.full(len(raw), np.nan)
        elif site[2] == "bi":
            sref, salt, _, counts = site
            eff = _bi_eff(ea, oa, sref, salt, counts, np.nan)
        elif site[2] == "split":
            eff = np.array([split_dosage(_panel_calls(site[3], i), ea, oa)[0]
                            for i in range(len(raw))], dtype=np.float64)
        else:
            sref, salt, _, genotypes = site
            eff = _cx_eff(ea, oa, sref, salt, genotypes, np.nan)
        miss = np.isnan(eff)              # missing genotype or unmatchable call
        if freq is None and eaf is not None:
            if miss.all():
                continue
            freq = float(eff[~miss].mean()) / 2.0
            eaf[key] = freq
        if missing is not None:
            missing += miss
        eff[miss] = 2.0 * (freq or 0.0)
        term = w * eff
        raw += term
        if bounds is not None:
            low, high, variance = bounds
            low += np.where(miss, min(0.0, 2*w), term)
            high += np.where(miss, max(0.0, 2*w), term)
            variance[miss] += w * w / 2       # the largest possible at any frequency
    return raw


def _panel_scores(terms: Iterable[_Term], kind: str | None, n: int, sites: _Sites,
                  eaf: _Frequencies | None, refs: _References) -> _PanelScores:
    scores = np.zeros((4, n), dtype=np.float64)
    missing = np.zeros(n, dtype=np.uint32)
    _accumulate(terms, kind, scores[0], sites, eaf, refs, scores[1:], missing)
    return _PanelScores(scores, missing)


_REF_UPDATE = ("UPDATE prs_models SET ref_allele=? WHERE chrom=? AND pos=? AND "
               "effect_allele=? AND other_allele IS ?")
_EAF_UPDATE = ("UPDATE prs_models SET panel_eaf=? WHERE chrom=? AND pos=? AND "
               "effect_allele=? AND other_allele IS ? AND effect_allele_freq IS NULL")


# Track edits to model inputs after a completed native fill. Keep the prior
# complete reference bytes for inspection and withhold the affected rank.
_MODEL_EDITS = {
    "prs_models": {"insert": ("NEW",), "update": ("OLD", "NEW"), "delete": ("OLD",)},
    "prs_scores": {"update of weight_type,score_id": ("OLD", "NEW"), "delete": ("OLD",)},
}


def _model_guards(conn: sqlite3.Connection, install: bool) -> None:
    for table, events in _MODEL_EDITS.items():
        for event, rows in events.items():
            name = f"panel_{table}_{event.split()[0]}"
            if install:
                marks = " ".join(
                    "INSERT OR IGNORE INTO prs_changed_models SELECT "
                    f"{row}.score_id WHERE EXISTS (SELECT 1 FROM prs_distributions "
                    f"WHERE score_id={row}.score_id);" for row in rows)
                conn.execute(f"CREATE TRIGGER {name} AFTER {event} ON {table} BEGIN {marks} END")
            else:
                conn.execute(f"DROP TRIGGER IF EXISTS {name}")


def _prepare_fill(conn: sqlite3.Connection) -> None:
    """Start of a --fill-eaf run: ensure prs_meta + the panel_eaf column, drop the
    version stamp inside the publication transaction, clear old
    panel_eaf values (a site no longer in the panel must not keep a stale frequency the
    genome side would impute with), and drop every distribution (all are rebuilt with
    the new frequencies; stale other-population rows would otherwise survive)."""
    if any(row[5] for row in conn.execute("PRAGMA table_info(prs_models)")):
        raise ValueError("reimport the legacy position-keyed score catalog from verified originals")
    conn.execute("CREATE TABLE IF NOT EXISTS prs_meta (key TEXT PRIMARY KEY, value TEXT)")
    conn.execute("DELETE FROM prs_meta WHERE key='distributions_version'")
    _model_guards(conn, False)
    conn.execute("CREATE TABLE IF NOT EXISTS prs_changed_models(score_id TEXT PRIMARY KEY)")
    conn.execute("DELETE FROM prs_changed_models")
    cols = {r[1] for r in conn.execute("PRAGMA table_info(prs_models)")}
    if "panel_eaf" not in cols:
        conn.execute("ALTER TABLE prs_models ADD COLUMN panel_eaf REAL")  # all NULL
    # An absent site in the new panel has neither a reference allele nor a
    # frequency. Clear both, including when migrating an old catalog.
    # Keep every change inside the caller’s publication transaction.
    hi = conn.execute("SELECT MAX(rowid) FROM prs_models").fetchone()[0] or 0
    for lo in range(0, hi + 1, 1_000_000):
        conn.execute("UPDATE prs_models SET panel_eaf=NULL, ref_allele=NULL "
                     "WHERE rowid>=? AND rowid<? AND "
                     "(panel_eaf IS NOT NULL OR ref_allele IS NOT NULL)",
                     (lo, lo + 1_000_000))
    conn.execute("DELETE FROM prs_distributions")


def _stamp_current(conn: sqlite3.Connection, panel_name: str) -> None:
    """End of a successful --fill-eaf run: distributions + panel_eaf match this code."""
    _model_guards(conn, True)
    conn.executemany("INSERT OR REPLACE INTO prs_meta VALUES (?,?)",
                     [("distributions_version", str(scoring.SCORING_VERSION)),
                      ("distributions_panel", panel_name)])


def _reference_row(line: str) -> _ReferenceRow:
    """Decode one private worker result before applying the reference backfill."""
    match json.loads(line):
        case [(str() | None) as ref, str() as ch, int() as pos, str() as ea, (str() | None) as oa]:
            return ref, ch, pos, ea, oa
    raise ValueError("invalid panel reference row")


def _frequency_row(line: str) -> _FrequencyRow:
    match json.loads(line):
        case [float() as freq, str() as ch, int() as pos, str() as ea, (str() | None) as oa]:
            return freq, ch, pos, ea, oa
    raise ValueError("invalid panel frequency row")


def _persist_eaf(conn: sqlite3.Connection, rows: Iterable[_FrequencyRow]) -> int:
    """Write panel effect-allele frequencies (rows of (eaf, chrom, pos, ea, oa)) into
    prs_models.panel_eaf for rows without a catalog frequency (catalog values untouched).
    Keyed on (chrom,pos) (idx_prs_models_pos) + the allele pair, so every score sharing
    the site and alleles gets the same number. Batch sizes bound the parameter buffers."""
    return _persist_panel_values(conn, _EAF_UPDATE, rows)


def _persist_panel_values(conn: sqlite3.Connection, sql: str,
                          rows: Iterable[_FrequencyRow | _ReferenceRow]) -> int:
    """Bound the input buffers during both panel-derived backfills."""
    n, batch = 0, []
    for r in rows:
        batch.append(r)
        if len(batch) >= 50_000:
            conn.executemany(sql, batch)
            n += len(batch)
            batch.clear()
    if batch:
        conn.executemany(sql, batch)
        n += len(batch)
    return n


def _lattice(raws: NDArray[np.float64]) -> list[float]:
    raws = np.sort(np.asarray(raws, dtype=np.float64))
    n = len(raws)
    if n <= _MAX_LATTICE:
        return [float(x) for x in raws]
    return [float(raws[i]) for i in lattice_indices(n)]


def _population_indices(
    samples: list[str], sample_pop: dict[str, str], min_n: int, fill_eaf: bool,
) -> dict[str, NDArray[np.intp]]:
    """Check that the requested rebuild has a viable cohort before clearing data."""
    if not samples or len(set(samples)) != len(samples):
        raise ValueError("the panel must contain distinct sample names")
    groups: dict[str, list[int]] = {}
    for i, name in enumerate(samples):
        pop = sample_pop.get(name)
        if pop:
            groups.setdefault(pop, []).append(i)
    if fill_eaf and not any(len(ix) >= min_n for ix in groups.values()):
        raise ValueError(f"no population has at least {min_n} matching panel samples")
    return {p: np.array(ix) for p, ix in groups.items()}


def _invalidate_plain_build(conn: sqlite3.Connection) -> None:
    """A plain build cannot inherit an old --fill-eaf stamp."""
    if conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='prs_meta'").fetchone():
        conn.execute("DELETE FROM prs_meta WHERE key='distributions_version'")


def _write_distributions(
    conn: sqlite3.Connection, vectors: Iterable[tuple[str, _PanelScores]],
    pop_idx: dict[str, NDArray[np.intp]], panel_name: str, min_n: int,
    force: bool, fill_eaf: bool,
) -> tuple[int, int]:
    """Apply the same resume, population size and version rules to either builder."""
    existing: set[tuple[str, str]] = set()
    if not force:
        existing = set(conn.execute(
            "SELECT score_id,reference_population FROM prs_distributions"))
    written = skipped = 0
    for sid, scores in vectors:
        raw, low, high, variance = scores.values
        # Every completion of a few unread rows, else the likely range (score_stability).
        reach = np.where(scores.missing <= FEW_TERMS, np.inf, SPREAD * np.sqrt(variance))
        low, high = np.maximum(low, raw - reach), np.minimum(high, raw + reach)
        for pop, idx in pop_idx.items():
            if len(idx) < min_n or (sid, pop) in existing:
                skipped += 1
                continue
            lattice = _lattice(raw[idx])
            payload: dict[str, list[float] | bool] = {"lattice": lattice, "complete": True}
            if len(idx) > _MAX_LATTICE or scores.missing[idx].any():
                payload = {"lattice": lattice, "lower": np.sort(low[idx]).tolist(),
                           "upper": np.sort(high[idx]).tolist()}
            conn.execute(
                "INSERT OR REPLACE INTO prs_distributions VALUES (?,?,?,?,?)",
                (sid, pop, json.dumps(payload, allow_nan=False), panel_name, len(idx)))
            written += 1
    if written and not fill_eaf:
        _invalidate_plain_build(conn)
    return written, skipped


def _input_versions(vcf: str, samples_path: str) -> tuple[str | None, ...]:
    return (catalog_sig(vcf), catalog_sig(samples_path),
            *(catalog_sig(p) if os.path.exists(p) else None for p in (vcf + ".tbi", vcf + ".csi")))


def build(prs_db: str, vcf: str, samples_path: str, panel_name: str,
          min_n: int, force: bool, fill_eaf: bool = False) -> dict[str, int]:
    original = catalog_version(prs_db)
    versions = _input_versions(vcf, samples_path)
    models = load_models(prs_db, fill_eaf)
    sample_pop = load_samples(samples_path)
    positions = {(chrom_key(row.chrom), row.pos)
                 for m in models.values() for row in m["variants"]}
    panel_samples, sites = read_panel(vcf, positions)
    n = len(panel_samples)

    pop_idx = _population_indices(panel_samples, sample_pop, min_n, fill_eaf)
    if catalog_version(prs_db) != original:
        raise RuntimeError("score catalog changed while reading the panel")
    if fill_eaf and not models:
        raise ValueError("score catalog is empty")

    refs: _References = {}
    eaf: _Frequencies | None = {} if fill_eaf else None
    with closing(sqlite3.connect(prs_db)) as conn, conn:
        conn.execute("BEGIN IMMEDIATE")
        if catalog_version(prs_db) != original:
            raise RuntimeError("score catalog changed while reading the panel")
        if fill_eaf:
            _prepare_fill(conn)
        vectors = ((sid, _panel_scores(m["variants"], m["weight_type"], n, sites, eaf, refs))
                   for sid, m in models.items())
        written, skipped = _write_distributions(
            conn, vectors, pop_idx, panel_name, min_n, force, fill_eaf)
        if written:
            _persist_panel_values(conn, _REF_UPDATE, ((v, *key) for key, v in refs.items()))
        if eaf:
            _persist_eaf(conn, ((v, *key) for key, v in eaf.items()))
        if fill_eaf:
            _stamp_current(conn, panel_name)
        if versions != _input_versions(vcf, samples_path):
            raise RuntimeError("panel inputs changed during distribution build")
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
    bgzipped+indexed panel next to `vcf`, reused while both inputs are unchanged, and
    returns its path. The subset carries ONLY that population, so the unchanged pipeline
    naturally produces just that one distribution. Requires bcftools."""
    inputs = _input_versions(vcf, samples_path)
    pop_of = load_samples(samples_path)
    keep = sorted(s for s, p in pop_of.items() if p == population)
    if not keep:
        raise SystemExit(f"ERROR: no samples with super_pop={population!r} in "
                         f"{samples_path} (have: {sorted(set(pop_of.values()))})")
    base = vcf[:-7] if vcf.endswith(".vcf.gz") else os.path.splitext(vcf)[0]
    out = f"{base}.{population}.prs.vcf.gz"
    stamp = Path(out + ".sources")
    if (stamp.is_file() and os.path.isfile(out) and os.path.isfile(out + ".tbi")
            and stamp.read_text() == json.dumps((inputs, catalog_sig(out), catalog_sig(out + ".tbi")))):
        print(f"reusing existing {population} panel subset: {out}", file=sys.stderr)
        return out
    print(f"subsetting panel to {len(keep)} {population} samples -> {out}", file=sys.stderr)
    with tempfile.TemporaryDirectory(dir=Path(out).parent) as tmp:
        sf = Path(tmp) / "samples"
        sf.write_text("\n".join(keep) + "\n")
        staged = os.path.join(tmp, "subset.vcf.gz")
        subprocess.run(["bcftools", "view", "-S", str(sf), "--force-samples", "-Oz",
                        "-o", staged, vcf], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        subprocess.run(["bcftools", "index", "-t", staged], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if inputs != _input_versions(vcf, samples_path):
            raise ValueError("panel inputs changed during subsetting")
        stamp.unlink(missing_ok=True)
        os.replace(staged, out)
        os.replace(staged + ".tbi", out + ".tbi")
        stamp.write_text(json.dumps((inputs, catalog_sig(out), catalog_sig(out + ".tbi"))))
    return out


def _chunks(prs_db: str, target: int, max_per_chunk: int | None = None) -> list[_Region]:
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


def _score_chunk(task: _ChunkTask) -> tuple[list[_ReferenceRow], list[_FrequencyRow]]:
    """Worker: score every score's variants in one genomic region against the panel and
    ADD each score's partial raw vector in place into the shared-memory accumulator
    (_W['arr'], one row per score) under _W['lock'] — so per-score vectors are never
    shipped back to the parent. (The old design returned {score_id: partial_vector} dicts
    the parent summed; at full-catalog scale that worker->parent traffic was regions x
    scores x samples — ~100MB per region at 5000 scores — the parent-side memory wall.
    Region sharding is kept, so each panel site is still parsed exactly once.) bcftools is
    restricted to the chunk's exact model sites (-T) and its stdout is streamed line by
    line, so only one VCF record is held in memory at a time. Returns the region's refmap
    [(ref, chrom, pos, ea, oa), ...] for the ref_allele backfill (the parent streams it to disk),
    and with fill_eaf the region's panel EAFs [(eaf, chrom, pos, ea, oa), ...] (see
    _accumulate) for the effect_allele_freq fill; else []."""
    prs_db, vcf, chrom, lo, hi, n, fill_eaf = task
    conn = sqlite3.connect(f"file:{prs_db}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    try:
        wtype: dict[str, str | None] = {
            r["score_id"]: r["weight_type"]
            for r in conn.execute("SELECT score_id, weight_type FROM prs_scores")}
        byscore: dict[str, list[_Term]] = {}
        positions: set[_Position] = set()
        for r in conn.execute(
                "SELECT score_id,chrom,pos,effect_allele,other_allele,weight,"
                f"{_freq_sql(conn, fill_eaf)} AS effect_allele_freq FROM prs_models "
                "WHERE chrom=? AND pos BETWEEN ? AND ? ORDER BY pos,rowid", (chrom, lo, hi)):
            byscore.setdefault(r["score_id"], []).append(_Term(*r[1:]))
            positions.add((chrom_key(r["chrom"]), r["pos"]))
    finally:
        conn.close()
    sites: _Sites = {}
    if positions:
        # -T (targets file) makes bcftools emit only the chunk's model sites instead of
        # every panel variant in the span. -r still index-jumps to the region.
        # bcftools matches chromosome labels literally in both -r and -T.
        names = chrom_aliases(chrom)
        regions = ",".join(f"{name}:{lo}-{hi}" for name in names)
        tf = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
        try:
            ordered = sorted(pos for (_c, pos) in positions)
            for name in names:
                for p in ordered:
                    tf.write(f"{name}\t{p}\n")
            tf.close()
            with subprocess.Popen(
                    ["bcftools", "view", "-r", regions, "-T", tf.name, vcf],
                    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True) as proc:
                assert proc.stdout is not None  # stdout=PIPE above
                verified = False
                for line in proc.stdout:
                    if line.startswith("##"):
                        continue
                    if line.startswith("#CHROM"):
                        if verified or _W is None or line.rstrip("\r\n").split("\t")[9:] != _W["samples"]:
                            raise ValueError("regional panel sample identity mismatch")
                        verified = True
                        continue
                    if not verified:
                        raise ValueError("missing regional panel header")
                    parsed = _parse_site(line.rstrip("\r\n").split("\t"), positions, n)
                    if parsed:
                        _add_site(sites, parsed)
            if not verified:
                raise ValueError("missing regional panel header")
            if proc.returncode:
                raise subprocess.CalledProcessError(proc.returncode, "bcftools view")
        finally:
            os.unlink(tf.name)
    refs: _References = {}
    # Sum each score's partial locally, then add into the shared matrix under the lock
    # (held only for the fast vector-adds, not the parse/score above). Concurrent regions
    # contribute to the same score row, so the add must be serialised.
    eaf: _Frequencies | None = {} if fill_eaf else None
    local = {sid: _panel_scores(vs, wtype.get(sid), n, sites, eaf, refs)
             for sid, vs in byscore.items()}
    if _W is None:
        raise RuntimeError("missing panel worker state")
    arr, lock, sid_row = _W["arr"], _W["lock"], _W["sid_row"]
    with lock:
        for sid, vec in local.items():
            arr[sid_row[sid]] += vec.values
            _W["missing"][sid_row[sid]] += vec.missing
    return ([(v, *key) for key, v in refs.items()],
            [(v, *key) for key, v in (eaf or {}).items()])


def build_parallel(prs_db: str, vcf: str, samples_path: str, panel_name: str,
                   min_n: int, force: bool, jobs: int, worker_mb: int = 256,
                   fill_eaf: bool = False) -> dict[str, int]:
    """Distribute the panel scoring work across `jobs` worker processes by genomic
    region. Each worker parses+scores its region (the parse was the bottleneck) and adds
    its partials straight into a shared-memory raw-score matrix (scoring is additive over
    sites), so no per-score vectors cross the process boundary. The ref_allele backfill is
    streamed to a temp file, never held whole in RAM. Requires a region-readable
    (bgzipped+indexed) panel + bcftools and the fork start method (Linux)."""
    with tempfile.TemporaryDirectory() as workdir:
        return _parallel_build(prs_db, vcf, samples_path, panel_name, min_n, force, jobs,
                               worker_mb, fill_eaf, workdir)


def _parallel_build(prs_db: str, vcf: str, samples_path: str, panel_name: str,
                    min_n: int, force: bool, jobs: int, worker_mb: int,
                    fill_eaf: bool, workdir: str) -> dict[str, int]:
    original = catalog_version(prs_db)
    versions = _input_versions(vcf, samples_path)
    samples = _panel_samples(vcf)
    n = len(samples)
    sample_pop = load_samples(samples_path)
    pop_idx = _population_indices(samples, sample_pop, min_n, fill_eaf)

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
    all_ids: list[str] = [r[0] for r in conn0.execute("SELECT score_id FROM prs_scores")]
    conn0.close()
    n_scores = len(all_ids)
    if not n_scores:
        raise ValueError("score catalog is empty")
    sid_row = {sid: i for i, sid in enumerate(all_ids)}

    # Workers accumulate every score's partial raw vector in place into ONE shared-memory
    # matrix (n_scores x 4 x n) instead of returning {sid: vector} dicts the parent sums.
    # Region sharding still reads each panel site once. fork: workers inherit `_W` (set
    # below) and the mmap, so nothing is pickled. the vectors and missing-call counts occupy 36 bytes per score and sample, independent of region count.
    global _W
    ctx = mp.get_context("fork")
    shm = shared_memory.SharedMemory(create=True, size=n_scores * n * 36)
    refmap_path = os.path.join(workdir, "reference.jsonl")
    eafmap_path = os.path.join(workdir, "frequency.jsonl")
    try:
        arr = np.ndarray((n_scores, 4, n), dtype=np.float64, buffer=shm.buf)
        arr[:] = 0.0
        missing = np.ndarray((n_scores, n), dtype=np.uint32, buffer=shm.buf, offset=arr.nbytes)
        missing[:] = 0
        _W = {"missing": missing, "samples": samples, "arr": arr, "lock": ctx.Lock(), "sid_row": sid_row}
        tasks = [(prs_db, vcf, c, lo, hi, n, fill_eaf) for (c, lo, hi) in chunks]
        # imap_unordered: results stream as workers finish (no in-order buffering), and
        # the parent collects each region's
        # refmap, which it streams to disk (~40M sites at full catalog would be ~4GB if
        # held in RAM as the old refmap_all list did).
        with open(refmap_path, "w") as rf, open(eafmap_path, "w") as ef, \
                ctx.Pool(jobs) as pool:
            for i, (refmap, eafmap) in enumerate(
                    pool.imap_unordered(_score_chunk, tasks), 1):
                for row in refmap:
                    rf.write(json.dumps(row) + "\n")
                for frequency in eafmap:            # json: other_allele may be None
                    ef.write(json.dumps(frequency) + "\n")
                print(f"  scored region {i}/{len(tasks)}", file=sys.stderr, flush=True)
        missing_total = missing.copy()
        raw_total = arr.copy()  # detach before the shared block is freed
    finally:
        _W = None
        del arr, missing  # release the buffer export so shm.close() doesn't BufferError
        shm.close()
        shm.unlink()

    if catalog_version(prs_db) != original:
        raise RuntimeError("score catalog changed while reading the panel")
    with closing(sqlite3.connect(prs_db)) as conn, conn:
        conn.execute("BEGIN IMMEDIATE")
        if catalog_version(prs_db) != original:
            raise RuntimeError("score catalog changed while reading the panel")
        if fill_eaf:
            _prepare_fill(conn)
        vectors = ((sid, _PanelScores(raw_total[i], missing_total[i])) for i, sid in enumerate(all_ids))
        written, skipped = _write_distributions(
            conn, vectors, pop_idx, panel_name, min_n, force, fill_eaf)
        n_eaf = 0
        if written:
            with open(refmap_path) as rf:
                _persist_panel_values(conn, _REF_UPDATE, (_reference_row(line) for line in rf))
        if fill_eaf:
            with open(eafmap_path) as ef:
                n_eaf = _persist_eaf(conn, (_frequency_row(line) for line in ef))
            _stamp_current(conn, panel_name)
        if versions != _input_versions(vcf, samples_path):
            raise RuntimeError("panel inputs changed during distribution build")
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
              f"prs_meta stamped v{scoring.SCORING_VERSION}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
