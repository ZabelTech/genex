"""Keep the served genome's PRS precompute fresh without operator steps
([[prs-scoring]]), and keep a scale-to-zero Fly machine awake while background work runs.

A precompute goes stale when prs.db is replaced (catalog signature) or the scoring code
changes (scoring.SCORING_VERSION) — i.e. after a data rollout or a deploy. Both the webapp's
startup and a polygenic_scores query that finds no fresh precompute call
`refresh_prs_precompute()`, which runs build_prs_precomputed.py for the served genome in
a background thread (deduplicated in-process; serialised across processes by the
script's own file lock).

Every few minutes Fly's proxy stops an auto_stop machine that has no request open at
that moment, even while a long job runs in the background (fly.toml). Short pings mostly
fall between two checks. `keep_awake()` covers such work: while active it holds one
request to the app's own public /health open, through the proxy, so the machine always
counts as busy. Off Fly (no FLY_APP_NAME / GENOSCOPE_KEEPAWAKE_URL) it is a no-op.
"""
from __future__ import annotations

import logging
import math
import os
import secrets
import sqlite3
import subprocess
import sys
import threading
import time
import urllib.request
from collections.abc import Iterator
from contextlib import closing, contextmanager
from contextvars import ContextVar
from pathlib import Path

from mcp_server import config, prs_lock, publication
from mcp_server.errors import GenoscopeError
from mcp_server.prs_store import coverage_stamp, precompute_fresh

# A managed publication can wrap its refresh child for resource supervision.
command_prefix = ContextVar[tuple[str, ...]]("prs_refresh_command_prefix", default=())
SCRIPT_DIR = Path(__file__).resolve().parent.parent
PRS_TIMEOUT = 6 * 60 * 60  # seconds per precompute, including waiting for the writer lock
_logger = logging.getLogger(__name__)

# Only this process can ask its own /health to hold a response open (webapp.health).
HOLD_HEADER = "X-Genoscope-Hold"
hold_token = secrets.token_urlsafe(32)

_awake_lock = threading.Condition()
_awake_n = 0
_awake_thread: threading.Thread | None = None


def _keepawake_url() -> str | None:
    if os.environ.get("GENOSCOPE_KEEPAWAKE_URL"):
        return os.environ["GENOSCOPE_KEEPAWAKE_URL"]
    app = os.environ.get("FLY_APP_NAME")      # set by Fly on every machine
    return f"https://{app}.fly.dev/health" if app else None


def keep_awake_settings() -> tuple[str, float] | None:
    """Read and validate the ping settings when keep-awake is enabled."""
    url = _keepawake_url()
    if not url:
        return None
    error = "GENOSCOPE_KEEPAWAKE_INTERVAL must be a finite positive number of seconds"
    try:
        interval = float(os.environ.get("GENOSCOPE_KEEPAWAKE_INTERVAL", "5"))
    except ValueError:
        raise ValueError(error) from None
    if not math.isfinite(interval) or interval <= 0:
        raise ValueError(error)
    return url, interval


def awake() -> bool:
    """Whether any work currently needs the machine."""
    return _awake_n > 0


def _ping_loop(url: str, interval: float) -> None:
    global _awake_thread
    request = urllib.request.Request(url, headers={HOLD_HEADER: hold_token})
    try:
        while True:
            with _awake_lock:
                if _awake_n == 0:
                    _awake_thread = None
                    return
            try:
                with urllib.request.urlopen(request, timeout=10) as r:
                    r.read()  # returns when the work ends or the connection drops
            except Exception:  # best effort: a failed request isn't fatal
                pass
            with _awake_lock:
                _awake_lock.wait_for(lambda: _awake_n == 0,
                                     timeout=min(interval, threading.TIMEOUT_MAX))
    finally:
        with _awake_lock:
            if _awake_thread is threading.current_thread():
                _awake_thread = None


@contextmanager
def keep_awake() -> Iterator[None]:
    """Hold the machine awake for the duration of the block (re-entrant, thread-safe)."""
    global _awake_n, _awake_thread
    settings = keep_awake_settings()
    if settings is None:
        yield
        return
    with _awake_lock:
        if _awake_thread is None:
            thread = threading.Thread(target=_ping_loop, args=settings,
                                      daemon=True, name="keep-awake")
            thread.start()
            _awake_thread = thread
        _awake_n += 1  # only acquire a reference once startup succeeds
    try:
        yield
    finally:
        with _awake_lock:
            _awake_n -= 1
            if _awake_n == 0:
                _awake_lock.notify_all()


_refresh_lock = threading.Lock()
_refreshing: dict[str, threading.Thread] = {}


def refresh_prs_precompute(genome_path: str | None = None,
                           prs_path: str | None = None) -> bool:
    """Start a background precompute for the served genome if it is stale or missing.
    True means started or already in flight. False means skipped or unable to start."""
    genome = genome_path or config.genome_db_path()
    prs = prs_path or config.prs_db_path()
    if not genome or not os.path.exists(genome) or not os.path.exists(prs):
        _logger.info("PRS refresh skipped (missing input)")
        return False
    with _refresh_lock:
        if genome in _refreshing:
            _logger.info("PRS refresh skipped (already running)")
            return True
        if precompute_fresh(genome, prs):
            _logger.info("PRS refresh skipped (fresh)")
            return False
        # A direct override can resolve to an unverified path. Do not start
        # background writers or keep-awake requests for quarantined evidence.
        try:
            uri = Path(genome).resolve().as_uri() + "?mode=ro"
            with closing(sqlite3.connect(uri, uri=True, timeout=0.25)) as db:
                coverage_stamp(db)
        except (GenoscopeError, sqlite3.Error, OSError):
            _logger.info("PRS refresh skipped (coverage unavailable)")
            return False
        try:
            t = threading.Thread(target=_run_precompute, args=(genome, prs), daemon=True,
                                 name="prs-refresh")
            t.start()
        except (RuntimeError, OSError):
            _logger.error("PRS refresh failed (thread start)")
            return False
        # Even a fast worker needs this lock to unregister itself.
        _refreshing[genome] = t
    return True


def _record(log: Path, event: str) -> None:
    """Keep local logging best effort, independent of child execution."""
    try:
        with open(log, "a") as fh:
            fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} PRS refresh {event}\n")
    except OSError:
        _logger.error("PRS refresh log unavailable. PRS refresh %s", event)


def _recover_after_failure(genome: str, log: Path) -> None:
    # A reaped writer may have spilled pages. Only SQLite can decide whether
    # rollback is needed. A completed commit will stay fresh on the next trigger.
    if not prs_lock.recover_prs_journal(genome):
        _record(log, "journal recovery deferred")


def _run_precompute(genome: str, prs: str) -> None:
    try:
        with publication.refresh_writer(Path(genome)) as fds:
            _refresh(genome, prs, fds)
    except OSError:
        _logger.info("PRS refresh skipped (upload writer unavailable)")
    finally:
        with _refresh_lock:
            if _refreshing.get(genome) is threading.current_thread():
                del _refreshing[genome]


def _refresh(genome: str, prs: str, fds: tuple[int, ...]) -> None:
    log = Path(genome).parent / "prs_refresh.log"
    try:
        _record(log, "started")
        with keep_awake():
            # run kills and reaps on timeout. Child output and exceptions can
            # contain paths and subject data, so only record the outcome.
            rc = subprocess.run(
                [*command_prefix.get(), sys.executable, str(SCRIPT_DIR / "build_prs_precomputed.py"),
                 "--genome", genome, "--prs", prs, "--if-stale"],
                stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                timeout=PRS_TIMEOUT, check=False, pass_fds=fds, env=prs_lock.child_env(fds)).returncode
        if rc == 0:
            _record(log, "succeeded")
        elif rc == 2:
            _record(log, "skipped (no catalog)")
        else:
            _recover_after_failure(genome, log)
            _record(log, f"failed (exit {rc})")
    except subprocess.TimeoutExpired:
        _recover_after_failure(genome, log)
        _record(log, "timed out")
    except (OSError, RuntimeError, ValueError):
        _record(log, "failed (worker setup or execution)")
