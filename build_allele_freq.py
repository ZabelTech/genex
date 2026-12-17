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
from contextlib import closing
from pathlib import Path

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


def _check_bgzf_complete(path):
    """gzip reads a BGZF file cut exactly on a block boundary as a normal EOF, silently
    dropping the rest; a complete BGZF file ends with the EOF marker block."""
    with open(path, "rb") as fh:
        head = fh.read(18)
        if head[:4] != b"\x1f\x8b\x08\x04" or head[12:14] != b"BC":
            return                                  # plain gzip: gzip itself detects cuts
        fh.seek(0, 2)
        if fh.tell() < 28 or (fh.seek(-28, 2), fh.read(28))[1] != _BGZF_EOF:
            raise SitesError("BGZF file has no EOF marker block: truncated copy?")


def _num(v, cast):
    try:
        return cast(v)
    except (TypeError, ValueError):
        return None


def _stream_sites(path, genome, stage, stats):
    """Read the sites file; per contig join against the genome and write staging rows.
    `genome` is a read-only connection, `stage` the staging connection. Fills `stats`."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        source = samples = None
        have_header = False
        for line in fh:
            if line.startswith("##"):
                if line.startswith("##genoscope_freq_source="):
                    source = line.split("=", 1)[1].strip()
                elif line.startswith("##genoscope_freq_samples="):
                    samples = _num(line.split("=", 1)[1].strip(), int)
            elif line.startswith("#CHROM"):
                have_header = True
                break
            else:
                break
        if not have_header:
            raise SitesError("sites file has no #CHROM header line")
        stats["source"], stats["samples"] = source, samples

        gmap = {}
        for (c,) in genome.execute("SELECT DISTINCT chrom FROM variants"):
            gmap.setdefault(_chrom_key(c), []).append(c)

        started, covered = set(), []
        cur = None
        lookup = best = rejected = None

        def flush():
            if cur is None:
                return
            # A matching record with unusable counts cannot establish absence.
            # Retain this distinction only if no valid duplicate won the key.
            for key in rejected:
                if key not in best:
                    ids = lookup[key]
                    ids = ids if isinstance(ids, list) else (ids,)
                    stage.executemany("INSERT INTO variant_freq_rejected VALUES (?)",
                                      ((vid,) for vid in ids))
                    stats["unusable"] += len(ids)

            def gen():              # streamed: no list of the contig's rows is built
                for key, rec in best.items():
                    ids = lookup[key]
                    for vid in (ids if isinstance(ids, list) else (ids,)):
                        stats["seen"] += 1
                        stats["ac_zero"] += rec[0] == 0
                        yield (vid, *rec)
            stage.executemany("INSERT INTO variant_freq VALUES (?,?,?,?,?,?,?,?,?)", gen())
            stage.commit()

        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 8:
                raise SitesError(f"sites line with {len(f)} columns (need 8): {line[:80]!r}")
            chrom = f[0]
            if chrom != cur:
                flush()
                if _chrom_key(chrom) in started:
                    raise SitesError(f"contig {chrom} reappears: the sites file is not "
                                     "grouped by contig")
                started.add(_chrom_key(chrom))
                covered.append(chrom)
                cur = chrom
                best = {}
                rejected = set()
                lookup = {}
                for g in gmap.get(_chrom_key(chrom), ()):
                    for vid, pos, ref, alt in genome.execute(
                            "SELECT id, pos, ref, alt FROM variants WHERE chrom=?", (g,)):
                        k = (pos, (ref or "").upper(), (alt or "").upper())
                        prev = lookup.get(k)       # an int, or a list for identical rows
                        if prev is None:
                            lookup[k] = vid
                        elif isinstance(prev, list):
                            prev.append(vid)
                        else:
                            lookup[k] = [prev, vid]
            try:
                pos = int(f[1])
            except ValueError:
                raise SitesError(f"non-numeric POS {f[1]!r} on {chrom}") from None
            stats["records"] += 1
            ref, alt = f[3].upper(), f[4].upper()
            if alt in ("", ".") or "," in alt or alt.startswith("<") or "*" in alt or "," in ref:
                stats["skipped_unsplit"] += 1
                # An unsplit record can list this allele even though its
                # per-allele frequencies cannot be read as a single number.
                if "," in alt:
                    for allele in alt.split(","):
                        if allele and allele != "." and not allele.startswith("<") and "*" not in allele:
                            if (pos, ref, allele) in lookup:
                                rejected.add((pos, ref, allele))
                continue
            key = (pos, ref, alt)
            if key not in lookup:
                continue
            info = {}
            for kv in f[7].split(";"):
                k, _, v = kv.partition("=")
                info[k] = v
            ac, an, af = (_num(info.get("AC"), int), _num(info.get("AN"), int),
                          _num(info.get("AF"), float))
            if not valid_counts(ac, an, af):
                stats["skipped_bad"] += 1
                rejected.add(key)
                continue
            pops = (_num(info.get(k), float) for k in _POP_KEYS)
            rec = (ac, an, af, *(p if valid_rate(p) else None for p in pops))
            old = best.get(key)
            if old is not None:
                stats["duplicate_keys"] += 1
                if ac <= old[0]:
                    continue
            best[key] = rec
        flush()
    if not covered:
        raise SitesError("sites file has no records")
    stats["covered"] = covered


def _swap(path, stage_path, meta, original):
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


def _rm_staging(stage_path):
    for p in (stage_path, stage_path + "-journal"):
        try:
            os.remove(p)
        except FileNotFoundError:
            pass


def _heal_hot_journal(path):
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


def main(argv=None) -> int:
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


def _build(path, sites):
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
            stats = dict(records=0, seen=0, ac_zero=0, duplicate_keys=0,
                         skipped_unsplit=0, skipped_bad=0, unusable=0)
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
                covered_keys = {_chrom_key(c) for c in stats["covered"]}
                # symbolic / '*' ALTs have no reference data, so they are never "covered"
                covered_rows = sum(n for c, n in gn.execute(
                    "SELECT chrom, COUNT(*) FROM variants WHERE NOT "
                    f"{UNREFERENCED_ALT_SQL} GROUP BY chrom")
                    if _chrom_key(c) in covered_keys)
            except sqlite3.Error as e:
                print(f"could not count genome rows: {e}", file=sys.stderr)
                return 1
        if (covered_rows > 0 and stats["seen"] == 0) or stats["skipped_bad"] > stats["seen"]:
            print(f"refusing to replace variant_freq: {stats['seen']:,} variants matched "
                  f"and {stats['skipped_bad']:,} matched records had unusable AC/AN/AF; "
                  f"{sites!r} does not look like the prepared 1000 Genomes sites file "
                  "(a wrong file would turn every variant into 'not seen'). "
                  "The existing table, if any, is untouched.", file=sys.stderr)
            return 1
        source = stats["source"]
        if source is None:
            print("warning: sites file has no ##genoscope_freq_source header; "
                  f"recording source as {SOURCE_LABEL!r}", file=sys.stderr)
            source = SOURCE_LABEL
        counts = {"rows": rows, "seen": stats["seen"], "ac_zero": stats["ac_zero"],
                  "not_seen": covered_rows - stats["seen"] - stats["unusable"],
                  "no_reference": rows - covered_rows + stats["unusable"],
                  "duplicate_keys": stats["duplicate_keys"],
                  "skipped_unsplit": stats["skipped_unsplit"],
                  "skipped_bad": stats["skipped_bad"]}
        meta = {"variant_freq_source": source,
                "variant_freq_samples": str(stats["samples"] if (stats["samples"] or 0) > 0
                                            else DEFAULT_SAMPLES),
                "variant_freq_contigs": json.dumps(stats["covered"]),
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
    print(f"records read {stats['records']:,}; " + "; ".join(
        f"{k} {v:,}" for k, v in counts.items())
        + f"; contigs covered {len(stats['covered'])}; swap {swap_s:.1f}s; "
        f"total {time.time() - t0:.1f}s -> {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
