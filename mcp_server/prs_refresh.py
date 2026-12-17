"""Keep the served genome's PRS precompute fresh without operator steps
([[prs-scoring]]), and keep a scale-to-zero Fly machine awake while background work runs.

A precompute goes stale when prs.db is replaced (catalog signature) or the scoring code
changes (_PRS_SCORING_VERSION) — i.e. after a data rollout or a deploy. Both the webapp's
startup and a polygenic_scores query that finds no fresh precompute call
`refresh_prs_precompute()`, which runs build_prs_precomputed.py for the served genome in
a background thread (deduplicated in-process; serialised across processes by the
script's own file lock).

Fly's proxy stops an auto_stop machine once no REQUESTS arrive, even while a long job
runs in the background (fly.toml). `keep_awake()` covers such work: while active it
requests the app's own public /health every minute, through the proxy, so the machine
counts as busy. Off Fly (no FLY_APP_NAME / GENOSCOPE_KEEPAWAKE_URL) it is a no-op.
"""
from __future__ import annotations

import os
import sqlite3
import subprocess
import sys
import threading
import time
import urllib.request
from contextlib import closing, contextmanager
from pathlib import Path

from mcp_server import config

SCRIPT_DIR = Path(__file__).resolve().parent.parent

_awake_lock = threading.Lock()
_awake_n = 0
_awake_thread: threading.Thread | None = None


def _keepawake_url() -> str | None:
    if os.environ.get("GENOSCOPE_KEEPAWAKE_URL"):
        return os.environ["GENOSCOPE_KEEPAWAKE_URL"]
    app = os.environ.get("FLY_APP_NAME")      # set by Fly on every machine
    return f"https://{app}.fly.dev/health" if app else None


def _ping_loop(url: str, interval: float) -> None:
    global _awake_thread
    while True:
        with _awake_lock:
            if _awake_n == 0:                 # last keep_awake() exited -> stop pinging
                _awake_thread = None
                return
        try:
            with urllib.request.urlopen(url, timeout=10) as r:
                r.read()
        except Exception:                     # best effort: a failed ping isn't fatal
            pass
        time.sleep(interval)


@contextmanager
def keep_awake():
    """Hold the machine awake for the duration of the block (re-entrant, thread-safe)."""
    global _awake_n, _awake_thread
    url = _keepawake_url()
    if not url:
        yield
        return
    interval = float(os.environ.get("GENOSCOPE_KEEPAWAKE_INTERVAL", "60"))
    with _awake_lock:
        _awake_n += 1
        if _awake_thread is None:
            _awake_thread = threading.Thread(target=_ping_loop, args=(url, interval),
                                             daemon=True, name="keep-awake")
            _awake_thread.start()
    try:
        yield
    finally:
        with _awake_lock:
            _awake_n -= 1


def precompute_fresh(genome_path: str, prs_path: str) -> bool:
    """True iff the genome holds a precompute for every score of this prs.db under the
    current catalog + scoring-code signature."""
    from mcp_server.tools import _prs_precompute_sig  # lazy: tools imports this module
    try:
        sig = _prs_precompute_sig(prs_path)
        with closing(sqlite3.connect(f"file:{genome_path}?mode=ro", uri=True)) as g, \
                closing(sqlite3.connect(f"file:{prs_path}?mode=ro", uri=True)) as p:
            have = {r[0] for r in g.execute(
                "SELECT score_id FROM prs_precomputed WHERE catalog_sig=?", (sig,))}
            want = {r[0] for r in p.execute("SELECT score_id FROM prs_scores")}
        return want <= have and sig == _prs_precompute_sig(prs_path)
    except (OSError, sqlite3.Error):       # missing precompute or a file being replaced
        return False


_refresh_lock = threading.Lock()
_refreshing: dict[str, threading.Thread] = {}


def refresh_prs_precompute(genome_path: str | None = None,
                           prs_path: str | None = None) -> bool:
    """Start a background precompute for the served genome if it is stale or missing.
    Returns True when one is running (started now or already in flight), False when
    there is nothing to do (fresh, or no genome / no prs.db)."""
    genome = genome_path or config.genome_db_path()
    prs = prs_path or config.prs_db_path()
    if not genome or not os.path.exists(genome) or not os.path.exists(prs):
        return False
    with _refresh_lock:
        t = _refreshing.get(genome)
        if t is not None and t.is_alive():
            return True
        if precompute_fresh(genome, prs):
            return False
        t = threading.Thread(target=_run_precompute, args=(genome, prs), daemon=True,
                             name="prs-refresh")
        _refreshing[genome] = t
        t.start()
    return True


def _run_precompute(genome: str, prs: str) -> None:
    log = Path(genome).with_name("prs_refresh.log")
    try:
        with keep_awake(), open(log, "a") as fh:
            fh.write(f"--- {time.strftime('%Y-%m-%d %H:%M:%S')} refresh (stale precompute)\n")
            fh.flush()
            subprocess.run([sys.executable, str(SCRIPT_DIR / "build_prs_precomputed.py"),
                            "--genome", genome, "--prs", prs, "--if-stale"],
                           stdout=fh, stderr=subprocess.STDOUT, check=False)
    except OSError:
        pass                                  # unwritable dir etc.; next trigger retries
