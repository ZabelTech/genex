"""Serialize PRS publication and SQLite rollback recovery for one genome."""
from __future__ import annotations

import fcntl
import os
import sqlite3
import threading
import time
from collections.abc import Iterator
from contextlib import ExitStack, closing, contextmanager
from fcntl import flock as directory_flock
from pathlib import Path
from typing import IO


# Root descriptors deliberately survive ASGI teardown and executor shutdown.
# The kernel releases the lock on the last close, including after SIGKILL.
_owners: dict[tuple[int, int], int] = {}
_guard = threading.Lock()
_JOB_FD = "GENOSCOPE_JOB_FD"
LOCK_TIMEOUT = 30.0


def _after_fork() -> None:
    # A fork without exec must neither inherit service authority nor block a
    # restart. Explicit subprocess pass_fds goes through exec instead.
    global _guard
    _guard = threading.Lock()
    for fd in _owners.values():
        os.close(fd)
    _owners.clear()


os.register_at_fork(after_in_child=_after_fork)


def _identity(directory: Path) -> tuple[int, int]:
    info = directory.stat()
    return info.st_dev, info.st_ino


def _acquire(root: Path, *, shared: bool = False, inherited: int | None = None) -> int:
    fd = inherited if inherited is not None else os.open(root, os.O_RDONLY | os.O_DIRECTORY)
    try:
        if not os.path.samestat(os.fstat(fd), root.stat()):
            raise BlockingIOError("Wrong upload volume descriptor")
        os.set_inheritable(fd, False)
        mode = fcntl.LOCK_SH if shared else fcntl.LOCK_EX
        directory_flock(fd, mode | fcntl.LOCK_NB)
        return fd
    except BaseException:
        if inherited is None:
            os.close(fd)
        raise


def service_owner(root: Path) -> int:
    """Claim the uploads directory for this process before serving or mutating."""
    root.mkdir(exist_ok=True, parents=True)
    with _guard:
        key = _identity(root)
        if key not in _owners:
            # Only the entrypoint exec chain (same PID) may take over fd 9.
            pid = os.environ.pop("GENOSCOPE_ENTRYPOINT_PID", None)
            if pid is not None and pid != str(os.getpid()):
                raise BlockingIOError("Invalid service descriptor inheritance")
            _owners[key] = _acquire(root, inherited=9 if pid is not None else None)
        return _owners[key]


@contextmanager
def volume(root: Path, *, job: bool = False) -> Iterator[int]:
    """Borrow the service lock or take a temporary offline lease.

    Job writers may coexist offline (SQLite + PRS sidecar). They cannot
    upgrade to service authority. Children get only the job-writer path.
    """
    with _guard:
        fd = _owners.get(_identity(root))
    if fd is not None:
        yield fd
    elif job and (delegated := os.getenv(_JOB_FD)) is not None:
        yield _acquire(root, inherited=int(delegated))
    else:
        fd = _acquire(root, shared=job)
        try:
            yield fd
        finally:
            os.close(fd)


@contextmanager
def genome_writer(genome: Path, *, estimate: bool = False) -> Iterator[None]:
    """Protect uploads/<job>/result.sqlite, including aliases to that path."""
    path = genome.resolve()
    if path.name == "result.sqlite":
        # The estimator publishes its BED after build() returns. A delegated
        # child already retains the lease until exit. Keep the offline CLI's
        # descriptor alive across that final rename too.
        if estimate and _JOB_FD not in os.environ:
            service_owner(path.parent.parent)
        with volume(path.parent.parent, job=True):
            yield
    else:
        yield


def child_fds(root: Path) -> tuple[int, ...]:
    """Pass only the service's matching descriptor to a writing subprocess."""
    with _guard:
        fd = _owners.get(_identity(root))
    return () if fd is None else (fd,)


def child_env(fds: tuple[int, ...]) -> dict[str, str] | None:
    return {**os.environ, _JOB_FD: str(fds[0])} if fds else None


@contextmanager
def job_lock(directory: Path, *, exclusive: bool) -> Iterator[None]:
    """Interoperate with export scratch locks; never wait during cleanup."""
    fd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        directory_flock(fd, (fcntl.LOCK_EX if exclusive else fcntl.LOCK_SH) | fcntl.LOCK_NB)
        yield
    finally:
        os.close(fd)


def bounded_lock(fd: int | IO[str], *, blocking: bool = True) -> None:
    deadline = time.monotonic() + LOCK_TIMEOUT
    while True:
        try:
            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return
        except BlockingIOError:
            if not blocking or time.monotonic() >= deadline:
                raise
            time.sleep(0.05)


@contextmanager
def prs_writer_lock(genome: Path, *, blocking: bool = True) -> Iterator[bool]:
    """Lock a resolved path and let SQLite recover any interrupted transaction."""
    # Never unlink the sidecar. That could split waiters across different inodes.
    with ExitStack() as stack:
        try:
            stack.enter_context(genome_writer(genome))
            if genome.stat().st_nlink != 1:
                raise BlockingIOError("Refusing to write a hard-linked genome")
            lock = stack.enter_context(open(str(genome) + ".prs-precompute.lock", "a"))
            bounded_lock(lock, blocking=blocking)
        except OSError:
            stack.close()
            locked = False
        else:
            locked = True

        # A killed writer can leave spilled pages that mode=ro cannot roll back.
        # Check *after* waiting, even if the journal didn't exist at lock entry.
        if locked and Path(str(genome) + "-journal").is_file():
            with closing(sqlite3.connect(genome.as_uri() + "?mode=rw", uri=True,
                                         timeout=120 if blocking else 0)) as db:
                db.execute("SELECT 1 FROM sqlite_master LIMIT 1").fetchone()
        yield locked


def recover_prs_journal(genome_path: str | Path) -> bool:
    """Best effort before read-only selection. Never wait for another writer."""
    try:
        genome = Path(genome_path).resolve()
        if not genome.is_file():
            return False
        if not Path(str(genome) + "-journal").is_file():
            return True
        with prs_writer_lock(genome, blocking=False) as locked:
            return locked
    except (OSError, sqlite3.Error):
        return False


def recover_upload_journals(uploads: Path) -> None:
    """Let normal read-only selection rank uploads after a writer crash."""
    for journal in uploads.glob("*/result.sqlite-journal"):
        recover_prs_journal(journal.with_name("result.sqlite"))
