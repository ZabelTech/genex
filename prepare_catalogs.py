#!/usr/bin/env python3
"""Build the catalog pieces the box can make for itself, so a fresh deployment does not
depend on someone remembering a manual step (DEPLOY.md §0, steps 5b and 6).

Two prerequisites are covered, both idempotent and both cheap to check:

* **`genoset_attrs` in `snpedia.db`** — derived from `snpedia_pages` in the same file by
  `build_snpedia_db.derive_genosets`, no network. A seeded `snpedia.db` can arrive with
  every other table but this one: that is how rz2 shipped, and the cost was silent —
  `query_findings(genoset=...)` answered "genoset table not built" while a plain
  `query_findings()` returned no genoset findings at all, hiding three real ones on that
  genome (gs144, gs191 impaired NSAID drug metabolism, gs325).
* **The prepared 1000 Genomes sites file** — made by `setup.sh` step 6. Without it
  `build_allele_freq.py` exits 2 ("nothing to do") and the genome quietly gets no
  population allele frequencies at all, which is the failure this script exists to stop.
  ~1.4 GB download plus a few minutes of `bcftools norm`, once per volume.

Exit codes follow the other build steps (webapp.py `_safe_step`): 0 something was built,
2 nothing to do (both already present), 1 a prerequisite could not be built. Being
best-effort is deliberate — a genome job must still finish when a catalog cannot be
prepared, with the phase recorded as failed rather than the upload lost.
"""
from __future__ import annotations

import argparse
import os
import shutil
import sqlite3
import subprocess
import sys
import time
from collections.abc import Callable
from contextlib import closing

from mcp_server import config

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def _has_table(conn: sqlite3.Connection, name: str) -> bool:
    return conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                        (name,)).fetchone() is not None


def ensure_genosets(snpedia: str, log: Callable[[str], None] = print) -> bool:
    """Derive `genoset_attrs` when it is missing. True when this call built it.

    Derived onto a copy and renamed into place: `derive_genosets` sets
    `journal_mode=OFF`, which is not safe for the read-only readers the server opens on
    the live file. The copy is verified before the swap (rows present, no table lost,
    `quick_check` clean) so a half-parsed catalog can never replace a working one.
    """
    if not os.path.exists(snpedia):
        log(f"genosets: {snpedia!r} not present — nothing to do")
        return False
    with closing(sqlite3.connect(f"file:{snpedia}?mode=ro", uri=True)) as c:
        if _has_table(c, "genoset_attrs"):
            n = c.execute("SELECT count(*) FROM genoset_attrs").fetchone()[0]
            log(f"genosets: genoset_attrs already present ({n} rows)")
            return False
        if not _has_table(c, "snpedia_pages"):
            raise RuntimeError(f"{snpedia!r} has no snpedia_pages to derive genosets from")
        before = {r[0] for r in c.execute(
            "SELECT name FROM sqlite_master WHERE type='table'")}

    import build_snpedia_db

    t0 = time.time()
    new = snpedia + ".genosets.tmp"
    if os.path.exists(new):
        os.remove(new)
    log(f"genosets: deriving into {os.path.basename(new)} "
        f"({os.path.getsize(snpedia) / 1e9:.1f} GB copy first)")
    shutil.copy2(snpedia, new)
    try:
        rows = build_snpedia_db.derive_genosets(new)
        with closing(sqlite3.connect(f"file:{new}?mode=ro", uri=True)) as c:
            after = {r[0] for r in c.execute(
                "SELECT name FROM sqlite_master WHERE type='table'")}
            n = c.execute("SELECT count(*) FROM genoset_attrs").fetchone()[0]
            ok = c.execute("PRAGMA quick_check").fetchone()[0]
        lost = before - after
        if not rows or not n or lost or ok != "ok":
            raise RuntimeError(f"refusing to swap in: rows={n} quick_check={ok} "
                               f"tables_lost={sorted(lost)}")
        shutil.copystat(snpedia, new)
        try:                                   # keep the server's own user/group
            st = os.stat(snpedia)
            os.chown(new, st.st_uid, st.st_gid)
        except (PermissionError, AttributeError):
            pass
        os.replace(new, snpedia)               # atomic within the volume
    except BaseException:
        if os.path.exists(new):
            os.remove(new)                     # the live file was never written
        raise
    log(f"genosets: {n} genosets derived in {time.time() - t0:.0f}s")
    return True


def ensure_sites_file(log: Callable[[str], None] = print) -> bool:
    """Prepare the 1000 Genomes sites file when it is missing. True when this call made
    it. Delegates to `setup.sh` (FREQ_ONLY=1) so there is one implementation of the
    download, contig filter and left-alignment."""
    sites = config.allele_freq_sites_path()
    if os.path.exists(sites) and os.path.exists(sites + ".tbi"):
        log(f"sites: already prepared ({os.path.getsize(sites) / 1e6:.0f} MB)")
        return False
    setup = os.path.join(SCRIPT_DIR, "setup.sh")
    if not os.path.exists(setup):
        raise RuntimeError(f"{setup!r} not found — cannot prepare {sites!r}")
    log(f"sites: preparing {sites!r} via setup.sh (FREQ_ONLY=1; ~1.4 GB download)")
    t0 = time.time()
    r = subprocess.run(["bash", setup], cwd=SCRIPT_DIR,
                       env={**os.environ, "FREQ_ONLY": "1", "FREQ_OUT": sites})
    if r.returncode != 0:
        raise RuntimeError(f"setup.sh step 6 exited {r.returncode}")
    # The raw download is not needed again and is the biggest thing on the volume.
    raw = os.path.join(SCRIPT_DIR, "ref", "1000G_phase3_sites.raw.vcf.gz")
    for p in (raw, raw + ".tbi"):
        if os.path.exists(p):
            os.remove(p)
            log(f"sites: removed {os.path.basename(p)}")
    log(f"sites: prepared in {time.time() - t0:.0f}s")
    return True


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snpedia", help="snpedia.db (default: config snpedia)")
    ap.add_argument("--skip-sites", action="store_true",
                    help="only ensure genoset_attrs (skip the 1.4 GB sites download)")
    args = ap.parse_args(argv)

    snpedia = args.snpedia or config.snpedia_db_path()
    built, failed = [], []
    for name, fn in (("genosets", lambda: ensure_genosets(snpedia)),
                     *(() if args.skip_sites else (("sites", ensure_sites_file),))):
        try:
            if fn():
                built.append(name)
        except Exception as e:                 # noqa: BLE001 — report, try the next one
            failed.append(f"{name}: {e}")
            print(f"ERROR {name}: {e}", file=sys.stderr)
    if failed:
        print(f"prepare_catalogs: {len(failed)} prerequisite(s) could not be built",
              file=sys.stderr)
        return 1
    if not built:
        print("prepare_catalogs: every catalog prerequisite is already present")
        return 2
    print(f"prepare_catalogs: built {', '.join(built)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
