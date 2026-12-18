"""Serialize PRS publication and SQLite rollback recovery for one genome."""
from __future__ import annotations

import fcntl
import sqlite3
from collections.abc import Iterator
from contextlib import ExitStack, closing, contextmanager
from pathlib import Path


@contextmanager
def prs_writer_lock(genome: Path, *, blocking: bool = True) -> Iterator[bool]:
    """Lock a resolved path and let SQLite recover any interrupted transaction."""
    # Never unlink the sidecar. That could split waiters across different inodes.
    with ExitStack() as stack:
        try:
            lock = stack.enter_context(open(str(genome) + ".prs-precompute.lock", "a"))
            fcntl.flock(lock, fcntl.LOCK_EX if blocking else fcntl.LOCK_EX | fcntl.LOCK_NB)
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
