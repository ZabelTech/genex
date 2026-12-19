#!/usr/bin/env python3
"""Join ONE genome against the prepared 1000 Genomes phase 3 sites file and write the
table `variant_freq` (global AF and AFR/AMR/EAS/EUR/SAS AF for every variant the reference
set has) plus `variant_freq_*` stamps in the genome's `meta` table (allele-frequencies
spec). The sites file is made once by setup.sh (bgzip, chr-prefixed, split, left-aligned).
Pure Python: the file is streamed once, contig by contig, against that contig's variants.

Matched rows go to a staging file next to the genome (`<genome>.freq.tmp`); one short
BEGIN IMMEDIATE transaction then swaps them in, so a failure leaves the previous table
and stamps untouched. Idempotent: a rerun gives the same table (only built_at changes).

Exit codes follow build_genome_summary.py (webapp.py `_safe_step`): 0 written,
1 failure (genome missing, a named sites file missing, sites file unreadable/malformed,
swap failed), 2 nothing to do (no `variants` table, or the default sites file is not
prepared on this machine).
"""
from __future__ import annotations

import argparse
import datetime
import fcntl
import gzip
import json
import os
import sqlite3
import sys
import time
import zlib
from collections.abc import Iterator
from contextlib import closing
from dataclasses import dataclass, field
from pathlib import Path
from typing import TypeVar

from mcp_server import config
from mcp_server.errors import GenoscopeError
from mcp_server.frequencies import (DEFAULT_SAMPLES, SOURCE_LABEL, UNREFERENCED_ALT_SQL,
                                    _chrom_key, valid_counts, valid_rate)

BUSY_TIMEOUT_S = 30          # write-lock acquisition limit for the swap (tests patch it)
_DDL = ("CREATE TABLE variant_freq (variant_id INTEGER PRIMARY KEY, ac INTEGER, "
        "an INTEGER, af REAL, afr_af REAL, amr_af REAL, eas_af REAL, eur_af REAL, "
        "sas_af REAL)")
_REJECTED = "CREATE TABLE variant_freq_rejected (variant_id INTEGER PRIMARY KEY)"
_POP_KEYS = ("AFR_AF", "AMR_AF", "EAS_AF", "EUR_AF", "SAS_AF")


# The 28-byte empty block that ends every complete BGZF file (htslib, SAM spec 4.1.2).
_BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


class SitesError(Exception):
    """The sites file is structurally malformed or unreadable (exit 1)."""


_Number = TypeVar("_Number", int, float)
_AlleleKey = tuple[int, str, str]
_AlleleLookup = dict[_AlleleKey, int | list[int]]
_Frequency = tuple[int, int, float, float | None, float | None, float | None,
                   float | None, float | None]


@dataclass
class _SiteStats:
    records: int = 0
    seen: int = 0
    ac_zero: int = 0
    duplicate_keys: int = 0
    skipped_unsplit: int = 0
    skipped_bad: int = 0
    unusable: int = 0
    source: str | None = None
    samples: int | None = None
    covered: list[str] = field(default_factory=list)


@dataclass(frozen=True, slots=True)
class _Site:
    chrom: str
    position_text: str
    ref: str
    alt: str
    info: str

    def position(self) -> int:
        try:
            return int(self.position_text)
        except ValueError:
            raise SitesError(f"non-numeric POS {self.position_text!r} on {self.chrom}") from None


@dataclass
class _ContigSites:
    lookup: _AlleleLookup
    best: dict[_AlleleKey, _Frequency] = field(default_factory=dict)
    rejected: set[_AlleleKey] = field(default_factory=set)


def _check_bgzf_complete(path: str) -> None:
    """gzip reads a BGZF file cut exactly on a block boundary as a normal EOF, silently
    dropping the rest; a complete BGZF file ends with the EOF marker block."""
    with open(path, "rb") as fh:
        head = fh.read(18)
        if head[:4] != b"\x1f\x8b\x08\x04" or head[12:14] != b"BC":
            return                                  # plain gzip: gzip itself detects cuts
        fh.seek(0, 2)
        if fh.tell() < 28 or (fh.seek(-28, 2), fh.read(28))[1] != _BGZF_EOF:
            raise SitesError("BGZF file has no EOF marker block: truncated copy?")


def _num(value: str | None, convert: type[_Number]) -> _Number | None:
    try:
        return convert(value) if value is not None else None
    except ValueError:
        return None


def _read_header(lines: Iterator[str]) -> tuple[str | None, int | None]:
    source = None
    samples = None
    for line in lines:
        if line.startswith("##genoscope_freq_source="):
            source = line.split("=", 1)[1].strip()
        elif line.startswith("##genoscope_freq_samples="):
            samples = _num(line.split("=", 1)[1].strip(), int)
        elif line.startswith("#CHROM"):
            return source, samples
        elif not line.startswith("##"):
            break
    raise SitesError("sites file has no #CHROM header line")


def _parse_sites(lines: Iterator[str]) -> Iterator[_Site]:
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) < 8:
            raise SitesError(f"sites line with {len(fields)} columns (need 8): {line[:80]!r}")
        yield _Site(fields[0], fields[1], fields[3].upper(), fields[4].upper(), fields[7])


def _parse_frequency(text: str) -> _Frequency | None:
    info = {}
    for entry in text.split(";"):
        key, _, value = entry.partition("=")
        info[key] = value
    ac = _num(info.get("AC"), int)
    an = _num(info.get("AN"), int)
    af = _num(info.get("AF"), float)
    if ac is None or an is None or af is None or not valid_counts(ac, an, af):
        return None
    pops = (_num(info.get(key), float) for key in _POP_KEYS)
    afr, amr, eas, eur, sas = (value if valid_rate(value) else None for value in pops)
    return ac, an, af, afr, amr, eas, eur, sas


def _variant_lookup(genome: sqlite3.Connection, chroms: list[str]) -> _AlleleLookup:
    lookup: _AlleleLookup = {}
    for chrom in chroms:
        for vid, pos, ref, alt in genome.execute(
                "SELECT id, pos, ref, alt FROM variants WHERE chrom=?", (chrom,)):
            key = (pos, (ref or "").upper(), (alt or "").upper())
            previous = lookup.get(key)
            if previous is None:
                lookup[key] = vid
            elif isinstance(previous, list):
                previous.append(vid)
            else:
                lookup[key] = [previous, vid]
    return lookup


def _aggregate_site(site: _Site, contig: _ContigSites, stats: _SiteStats) -> None:
    pos, ref, alt = site.position(), site.ref, site.alt
    stats.records += 1
    if alt in ("", ".") or "," in alt or alt.startswith("<") or "*" in alt or "," in ref:
        stats.skipped_unsplit += 1
        # An unsplit record can list this allele without usable per-allele frequencies.
        if "," in alt:
            for allele in alt.split(","):
                key = (pos, ref, allele)
                if (allele and allele != "." and not allele.startswith("<") and "*" not in allele
                        and key in contig.lookup):
                    contig.rejected.add(key)
        return
    key = (pos, ref, alt)
    if key not in contig.lookup:
        return
    frequency = _parse_frequency(site.info)
    if frequency is None:
        stats.skipped_bad += 1
        contig.rejected.add(key)
        return
    previous = contig.best.get(key)
    if previous is not None:
        stats.duplicate_keys += 1
        if frequency[0] <= previous[0]:
            return
    contig.best[key] = frequency


def _write_contig(stage: sqlite3.Connection, contig: _ContigSites, stats: _SiteStats) -> None:
    # A matching record with unusable counts cannot establish absence. Retain
    # this distinction only if no valid duplicate won the key.
    for key in contig.rejected:
        if key not in contig.best:
            vids = contig.lookup[key]
            ids = vids if isinstance(vids, list) else (vids,)
            stage.executemany("INSERT INTO variant_freq_rejected VALUES (?)",
                              ((vid,) for vid in ids))
            stats.unusable += len(ids)

    def rows() -> Iterator[tuple[int, *_Frequency]]:
        for key, frequency in contig.best.items():
            vids = contig.lookup[key]
            for vid in (vids if isinstance(vids, list) else (vids,)):
                stats.seen += 1
                stats.ac_zero += frequency[0] == 0
                yield (vid, *frequency)

    stage.executemany("INSERT INTO variant_freq VALUES (?,?,?,?,?,?,?,?,?)", rows())
    stage.commit()


def _stream_sites(path: str, genome: sqlite3.Connection, stage: sqlite3.Connection,
                  stats: _SiteStats) -> None:
    """Read the sites file and join one contig at a time into the staging file."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        stats.source, stats.samples = _read_header(fh)
        genome_chroms: dict[str, list[str]] = {}
        for (chrom,) in genome.execute("SELECT DISTINCT chrom FROM variants"):
            genome_chroms.setdefault(_chrom_key(chrom), []).append(chrom)
        started: set[str] = set()
        current_chrom = None
        contig = None
        for site in _parse_sites(fh):
            if contig is None or site.chrom != current_chrom:
                if contig is not None:
                    _write_contig(stage, contig, stats)
                    contig = None
                chrom_key = _chrom_key(site.chrom)
                if chrom_key in started:
                    raise SitesError(f"contig {site.chrom} reappears: the sites file is not "
                                     "grouped by contig")
                started.add(chrom_key)
                stats.covered.append(site.chrom)
                current_chrom = site.chrom
                contig = _ContigSites(_variant_lookup(genome, genome_chroms.get(chrom_key, [])))
            _aggregate_site(site, contig, stats)
        if contig is not None:
            _write_contig(stage, contig, stats)
    if not stats.covered:
        raise SitesError("sites file has no records")


def _swap(path: str, stage_path: str, meta: dict[str, str], original: os.stat_result) -> None:
    """The one short write transaction: replace variant_freq and the meta stamps."""
    con = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=rw", uri=True,
                          timeout=BUSY_TIMEOUT_S, isolation_level=None)
    try:
        con.execute("ATTACH DATABASE ? AS stg", (stage_path,))
        con.execute("BEGIN IMMEDIATE")
        try:
            if not os.path.samestat(original, os.stat(path)):
                raise OSError("the genome changed during the frequency build")
            con.execute("DROP TABLE IF EXISTS main.variant_freq")   # qualified: stg has one too
            con.execute(_DDL.replace("TABLE variant_freq", "TABLE main.variant_freq"))
            con.execute("INSERT INTO main.variant_freq SELECT * FROM stg.variant_freq")
            con.execute("DROP TABLE IF EXISTS main.variant_freq_rejected")
            if con.execute("SELECT 1 FROM stg.variant_freq_rejected LIMIT 1").fetchone():
                con.execute(_REJECTED.replace("TABLE variant_freq", "TABLE main.variant_freq"))
                con.execute("INSERT INTO main.variant_freq_rejected "
                            "SELECT * FROM stg.variant_freq_rejected")
            con.executemany("INSERT OR REPLACE INTO meta(key, value) VALUES (?, ?)",
                            list(meta.items()))
            con.execute("COMMIT")
        except BaseException:
            con.execute("ROLLBACK")
            raise
        con.execute("DETACH DATABASE stg")
    finally:
        con.close()


def _rm_staging(stage_path: str) -> None:
    for p in (stage_path, stage_path + "-journal"):
        try:
            os.remove(p)
        except FileNotFoundError:
            pass


def _heal_hot_journal(path: str) -> None:
    """A build killed between BEGIN IMMEDIATE and COMMIT leaves `<genome>-journal`; every
    read-only connection (this script's read phase, every MCP tool) then fails with
    "attempt to write a readonly database". One read-write open plus a trivial SELECT
    makes SQLite roll that journal back, so a rerun self-heals."""
    try:
        with closing(sqlite3.connect(Path(path).resolve().as_uri() + "?mode=rw", uri=True,
                                     timeout=BUSY_TIMEOUT_S)) as c:
            c.execute("SELECT 1 FROM sqlite_master LIMIT 1").fetchall()
    except sqlite3.Error as e:
        print(f"warning: could not open {path!r} read-write to recover a journal: {e}",
              file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", help="genome DB (default: config genome)")
    ap.add_argument("--sites", help="prepared 1000G sites file "
                    "(default: $ALLELE_FREQ_SITES or ref/1000G_phase3_sites_GRCh37_chr.vcf.gz)")
    args = ap.parse_args(argv)

    path = args.genome or config.genome_db_path()
    if not path or not os.path.exists(path):
        print(f"genome DB not found: {path!r}", file=sys.stderr)
        return 1
    explicit = bool(args.sites or os.environ.get("ALLELE_FREQ_SITES"))
    sites = args.sites or config.allele_freq_sites_path()
    if not os.path.exists(sites):
        if explicit:
            print(f"sites file not found: {sites!r}", file=sys.stderr)
            return 1
        print(f"sites file {sites!r} is not prepared on this machine — nothing to do "
              "(run setup.sh)")
        return 2
    # A second builder must not unlink or swap the first one's staging file.
    try:
        with open(path + ".freq.lock", "a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return _build(path, sites)
    except (OSError, sqlite3.Error, GenoscopeError) as e:
        print(f"cannot build allele frequencies for {path!r}: {e}", file=sys.stderr)
        return 1


def _build(path: str, sites: str) -> int:
    t0 = time.time()
    original = os.stat(path)
    _heal_hot_journal(path)
    stage_path = path + ".freq.tmp"
    stage = None
    try:
        with closing(sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)) as gn:
            if gn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND "
                          "name='variants'").fetchone() is None:
                print(f"no variants table in {path!r} — nothing to do")
                return 2
            config.require_genome_schema(gn)
            _rm_staging(stage_path)
            stats = _SiteStats()
            try:
                _check_bgzf_complete(sites)
                stage = sqlite3.connect(stage_path)
                stage.execute("PRAGMA journal_mode=OFF")
                stage.execute("PRAGMA synchronous=OFF")
                stage.execute(_DDL)
                stage.execute(_REJECTED)
                _stream_sites(sites, gn, stage, stats)
                stage.commit()
                stage.close()
                stage = None
            except (OSError, EOFError, UnicodeDecodeError, zlib.error, SitesError) as e:
                # OSError covers gzip.BadGzipFile; zlib.error a corrupt deflate payload
                print(f"sites file {sites!r} unreadable or malformed: {e}", file=sys.stderr)
                return 1
            except sqlite3.Error as e:
                print(f"database error while joining (genome or staging file): {e}",
                      file=sys.stderr)
                return 1
            try:
                rows = gn.execute("SELECT COUNT(*) FROM variants").fetchone()[0]
                covered_keys = {_chrom_key(c) for c in stats.covered}
                # symbolic / '*' ALTs have no reference data, so they are never "covered"
                covered_rows = sum(n for c, n in gn.execute(
                    "SELECT chrom, COUNT(*) FROM variants WHERE NOT "
                    f"{UNREFERENCED_ALT_SQL} GROUP BY chrom")
                    if _chrom_key(c) in covered_keys)
            except sqlite3.Error as e:
                print(f"could not count genome rows: {e}", file=sys.stderr)
                return 1
        if (covered_rows > 0 and stats.seen == 0) or stats.skipped_bad > stats.seen:
            print(f"refusing to replace variant_freq: {stats.seen:,} variants matched "
                  f"and {stats.skipped_bad:,} matched records had unusable AC/AN/AF; "
                  f"{sites!r} does not look like the prepared 1000 Genomes sites file "
                  "(a wrong file would turn every variant into 'not seen'). "
                  "The existing table, if any, is untouched.", file=sys.stderr)
            return 1
        source = stats.source
        if source is None:
            print("warning: sites file has no ##genoscope_freq_source header; "
                  f"recording source as {SOURCE_LABEL!r}", file=sys.stderr)
            source = SOURCE_LABEL
        counts = {"rows": rows, "seen": stats.seen, "ac_zero": stats.ac_zero,
                  "not_seen": covered_rows - stats.seen - stats.unusable,
                  "no_reference": rows - covered_rows + stats.unusable,
                  "duplicate_keys": stats.duplicate_keys,
                  "skipped_unsplit": stats.skipped_unsplit,
                  "skipped_bad": stats.skipped_bad}
        meta = {"variant_freq_source": source,
                "variant_freq_samples": str(stats.samples if stats.samples is not None and stats.samples > 0
                                            else DEFAULT_SAMPLES),
                "variant_freq_contigs": json.dumps(stats.covered),
                "variant_freq_counts": json.dumps(counts),
                "variant_freq_built_at": datetime.datetime.now(datetime.timezone.utc)
                .strftime("%Y-%m-%dT%H:%M:%S.%fZ"),
                "variant_freq_sites": os.path.basename(sites)}
        t_swap = time.time()
        try:
            _swap(path, stage_path, meta, original)
        except (sqlite3.Error, OSError) as e:
            print(f"could not write variant_freq to {path!r}: {e}", file=sys.stderr)
            return 1
        swap_s = time.time() - t_swap
    finally:
        if stage is not None:
            try:
                stage.close()
            except sqlite3.Error:
                pass
        _rm_staging(stage_path)
    print(f"records read {stats.records:,}; " + "; ".join(
        f"{k} {v:,}" for k, v in counts.items())
        + f"; contigs covered {len(stats.covered)}; swap {swap_s:.1f}s; "
        f"total {time.time() - t0:.1f}s -> {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
