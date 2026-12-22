"""One authoritative genome selection per uploads volume.

Run `python -m mcp_server.publication activate JOB_ID` to select a completed
upload or `rollback JOB_ID` to return to a previous one. Both commands validate
the target and create a fresh generation. With a running service add --live
to switch between bound results. Stop the service for adoption or repair.
On a pre-registry volume, inspect the
upload first and use `activate JOB_ID --adopt-legacy` for a compatible, positively
marked result with no publication ID. Unmarked results need reprocessing.
If a volume copy changes file inodes, inspect the copy and run activate again
on the selected job. A copied database must still match its original job ID.

The last submission is only a UI bookmark. Neither it nor a directory listing
can select a genome. A lost registry requires deliberate operator recovery.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sqlite3
import stat
import tempfile
import threading
import time
import uuid
import weakref
from collections.abc import Iterator
from contextlib import ExitStack, closing, contextmanager
from dataclasses import dataclass, replace
from pathlib import Path
from typing import TYPE_CHECKING, Literal

from . import variant_identity
from .coverage import verified_track
from .errors import GenoscopeError, NotFound

if TYPE_CHECKING:
    from .admission import Lease

# A PRS refresh can hold an exclusive SQLite lock from a dirty-page spill
# through commit. Allow data reads to wait on that lock during both selection
# and use. Status probes and publication operations keep their shorter wait.
READ_TIMEOUT = 2.0
_PROBE_TIMEOUT = 0.25
PUBLICATION_LOCK = ".publication.lock"
REGISTRY = ".active.json"
INITIALIZED = ".registry-created"
LAST_UPLOAD = ".last-upload"
_RECEIVING = ".receiving-upload"
_JOB = re.compile(r"[a-zA-Z0-9_-]{1,128}")
_ID = re.compile(r"[a-f0-9]{32}")
State = Literal["empty", "cleared", "active", "direct", "migration_required", "busy", "unavailable"]


def require_genome_schema(conn: sqlite3.Connection) -> None:
    """Check all columns the uploader creates, including optional measurements."""
    try:
        conn.execute("SELECT v.id,v.chrom,v.pos,v.rsid,v.ref,v.alt,v.qual,v.filter,"
                     "v.gt,v.dp,v.gq,v.info,m.key,m.value FROM variants v, meta m LIMIT 0")
    except sqlite3.OperationalError as exc:
        if getattr(exc, "sqlite_errorcode", None) != sqlite3.SQLITE_ERROR:
            raise
        raise GenoscopeError("incompatible genome database", entity="genome",
                             suggestion="Reprocess the original VCF with the current uploader.") from exc
    verified_track(conn)


def require_storage_build(db: sqlite3.Connection, *, direct: bool = False) -> None:
    """Stored coordinates must be GRCh37 even when a query can be lifted."""
    # coordinates imports config, which uses this module for genome selection.
    from .coordinates import normalize_build

    source = "Direct genome database" if direct else "Upload database"
    suggestion = ("Reprocess the original VCF with the current uploader. Obtain a GRCh37 "
                  "VCF first if the source uses another assembly.")
    if direct:
        suggestion += " Point $GENOME_DB at the resulting result.sqlite."
    rows = db.execute("SELECT value FROM meta WHERE key='build' LIMIT 2").fetchall()
    if len(rows) != 1 or rows[0][0] is None or not str(rows[0][0]).strip():
        raise GenoscopeError(f"{source} must have one nonempty meta.build value",
                             entity="genome", suggestion=suggestion)
    try:
        build = normalize_build(rows[0][0])
    except GenoscopeError:
        raise GenoscopeError(f"{source} has an unknown meta.build value",
                             entity="genome", suggestion=suggestion) from None
    if build != "GRCh37":
        raise GenoscopeError(f"{source} has meta.build {build}. GRCh37 is required.",
                             entity="genome", suggestion=suggestion)


def _identity(db: sqlite3.Connection) -> tuple[str | None, str | None, str | None]:
    rows = db.execute("SELECT key,value FROM meta WHERE key IN "
                      "('published_ns', 'publication_id', 'publication_job')").fetchall()
    fields = dict(rows)
    _check(len(fields) == len(rows))
    return fields.get("published_ns"), fields.get("publication_id"), fields.get("publication_job")


def _complete(stamp: str | None) -> bool:
    return isinstance(stamp, str) and bool(re.fullmatch(r"[0-9]{1,20}", stamp)) and int(stamp) > 0


def _check(condition: bool) -> None:
    if not condition:
        raise GenoscopeError("Cannot verify genome publication", entity="genome",
                             suggestion="Verify the upload before explicitly activating it.")


def _busy(exc: BaseException | None) -> bool:
    return getattr(exc, "sqlite_errorcode", 0) & 0xFF in (
        sqlite3.SQLITE_BUSY, sqlite3.SQLITE_LOCKED, sqlite3.SQLITE_READONLY,
        sqlite3.SQLITE_IOERR, sqlite3.SQLITE_CANTOPEN)


def _open(path: Path, mode: str = "ro", *, timeout: float = _PROBE_TIMEOUT) -> sqlite3.Connection:
    return sqlite3.connect(path.resolve().as_uri() + "?mode=" + mode, uri=True,
                           timeout=timeout, check_same_thread=False)


@dataclass(frozen=True)
class UploadIdentity:
    """One completed upload, including a marked legacy file without a registry ID."""
    device: int
    inode: int
    stamp: str
    publication_id: str | None
    job: str | None

    def verify_copy(self, db: sqlite3.Connection) -> None:
        _check(_identity(db) == (self.stamp, self.publication_id, self.job))
        require_genome_schema(db)
        require_storage_build(db)


def _inspect_upload(path: Path, validate_schema: bool) -> UploadIdentity | Literal["pending"] | None:
    if not path.is_file() or path.is_symlink() or path.parent.is_symlink():
        return None
    info = path.stat()
    with closing(_open(path)) as db:
        db.execute("BEGIN")
        stamp, publication_id, job = _identity(db)
        if stamp == "pending":
            return "pending"
        if not _complete(stamp) or stamp is None:
            return None
        require_storage_build(db)
        if validate_schema:
            require_genome_schema(db)
            if job is not None or publication_id is not None:
                _check(job == path.parent.name and isinstance(publication_id, str)
                       and bool(_ID.fullmatch(publication_id)))
            selected = _read_registry(path.parent.parent)
            if selected.job_id == path.parent.name:
                _check(selected.publication_id == publication_id and selected.inode == info.st_ino)
            _check(not path.is_symlink() and not path.parent.is_symlink()
                   and os.path.samestat(info, path.stat()))
        return UploadIdentity(info.st_dev, info.st_ino, stamp, publication_id, job)


def upload_identity(path: Path) -> UploadIdentity:
    """Capture a validated identity for explicit-ID access without changing selection."""
    identity = _inspect_upload(path, validate_schema=True)
    if not isinstance(identity, UploadIdentity):
        raise GenoscopeError("Incomplete publication", entity="genome")
    return identity


def upload_publication(path: Path, *, validate_schema: bool = False) -> int | Literal["pending"] | None:
    """Inspect one job by explicit ID. Its timestamp is never a selection key."""
    try:
        identity = _inspect_upload(path, validate_schema)
        return int(identity.stamp) if isinstance(identity, UploadIdentity) else identity
    except GenoscopeError:
        if validate_schema:
            raise
        return None
    except sqlite3.Error as exc:
        if _busy(exc):
            raise
        return None


@dataclass(frozen=True)
class Selection:
    """A session or request can pin this immutable selection, including absence."""
    state: State
    generation: str | None = None
    path: str | None = None
    job_id: str | None = None
    publication_id: str | None = None
    inode: int | None = None
    device: int | None = None

    def verified(self, *, timeout: float = _PROBE_TIMEOUT) -> Selection:
        """For consumers that need availability before they open their own connection."""
        if self.state in ("active", "direct"):
            try:
                self.connect(timeout=timeout).close()
            except GenoscopeError as exc:
                return replace(self, path=None, state="busy" if _busy(exc.__cause__) else "unavailable")
        return self

    def connect(self, *, timeout: float = READ_TIMEOUT) -> sqlite3.Connection:
        """Verify the actual connection. Never follow a newer activation here."""
        if self.state == "busy":
            raise GenoscopeError("Genome database busy or awaiting recovery", entity="genome",
                                 suggestion="Retry after recovery or the current write completes.")
        if self.state == "migration_required":
            raise GenoscopeError("Genome unavailable. Upload migration required", entity="genome",
                                 suggestion="Verify and explicitly activate a completed upload.")
        if self.state == "unavailable" and not self.path:
            raise GenoscopeError("Active genome unavailable", entity="genome",
                                 suggestion="Verify the registry and explicitly activate a valid upload.")
        if not self.path or self.state == "unavailable":
            raise NotFound("genome data is not available on this server", entity="genome",
                           suggestion="set $GENOME_DB to a valid path")
        path = Path(self.path)
        try:
            self._verify_file(path)
            db = _open(path, timeout=timeout)
            try:
                db.row_factory = sqlite3.Row
                require_genome_schema(db)
                require_storage_build(db, direct=self.state == "direct")
                variant_identity.prepare_reads(db)
                if self.job_id:
                    stamp, publication_id, job = _identity(db)
                    _check(_complete(stamp) and publication_id == self.publication_id and job == self.job_id)
                self._verify_file(path)
            except BaseException:
                db.close()
                raise
            return db
        except (sqlite3.Error, OSError) as exc:
            message = "Genome database busy" if _busy(exc) else "Active genome unavailable"
            raise GenoscopeError(message, entity="genome") from exc

    def _verify_file(self, path: Path) -> None:
        if self.job_id:
            _check(not path.is_symlink() and not path.parent.is_symlink())
        stat = path.stat()
        _check(stat.st_ino == self.inode and (self.device is None or stat.st_dev == self.device))


# Hold the inode while a request or session can still use its selection.
# On Linux this prevents unlink + recreate from recycling an old inode number.
# O_PATH does not interfere with SQLite's POSIX locks.
_direct_lock = threading.Lock()
_direct: Selection | None = None


def direct(path: str) -> Selection:
    """An atomic file replacement changes generation. In-place PRS writes do not."""
    global _direct
    with _direct_lock:
        try:
            info = os.stat(path)
            if not stat.S_ISREG(info.st_mode):
                raise OSError("not a regular file")
            if _direct and (_direct.path, _direct.device, _direct.inode) == (
                    path, info.st_dev, info.st_ino):
                return _direct
            fd = os.open(path, os.O_PATH) if hasattr(os, "O_PATH") else None
        except OSError:
            _direct = None
            return Selection("unavailable", path=path)
        if fd is not None:
            info = os.fstat(fd)
        selected = Selection("direct", uuid.uuid4().hex, path, inode=info.st_ino, device=info.st_dev)
        if fd is not None:
            weakref.finalize(selected, os.close, fd)
        _direct = selected
        return selected


def _encode(selected: Selection) -> bytes:
    record = dict(version=1, state=selected.state, generation=selected.generation,
                  job_id=selected.job_id, publication_id=selected.publication_id, inode=selected.inode)
    record["checksum"] = hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()
    return json.dumps(record, sort_keys=True).encode() + b"\n"


def _read_registry(uploads: Path) -> Selection:
    """Readers see either side of one atomic replace, with no writer lock."""
    try:
        registry = uploads / REGISTRY
        try:
            _check(stat.S_ISREG(registry.lstat().st_mode))
            with registry.open("rb") as f:
                raw = f.read(1024)
        except FileNotFoundError:
            if not uploads.exists():
                return Selection("empty")
            if (uploads / INITIALIZED).exists():
                return Selection("unavailable")
            if any(p.is_dir() for p in uploads.iterdir()):
                return Selection("migration_required")
            return Selection("empty")
        data = json.loads(raw)
        state, job, pid, inode = data["state"], data["job_id"], data["publication_id"], data["inode"]
        _check((state == "empty" and data["generation"] is None)
               or bool(_ID.fullmatch(data["generation"])))
        path = None
        if state == "active":
            _check(bool(_JOB.fullmatch(job) and _ID.fullmatch(pid)) and type(inode) is int and inode > 0)
            path = str(uploads / job / "result.sqlite")
        else:
            _check(state in ("empty", "cleared") and job is pid is inode is None)
        selected = Selection(state, data["generation"], path, job, pid, inode)
        _check(_encode(selected) == raw)
        return selected
    except (OSError, ValueError, TypeError, KeyError, RecursionError, GenoscopeError):
        return Selection("unavailable")


def resolve(uploads: Path, *, timeout: float = _PROBE_TIMEOUT) -> Selection:
    """Resolve and verify only the selected result, including after a restart."""
    return _read_registry(uploads).verified(timeout=timeout)


@contextmanager
def refresh_writer(genome: Path) -> Iterator[tuple[int, ...]]:
    """Keep refresh, its child, and failure recovery inside one admission."""
    from . import admission, prs_lock, prs_refresh

    path = genome.resolve()
    managed = path.name == "result.sqlite"
    root = path.parent.parent if managed else path.parent
    with (prs_lock.genome_writer(path), prs_lock.job_lock(path.parent, exclusive=False),
          admission.hold(root, "refresh", directory=path.parent, managed=managed)):
        size = path.stat().st_size
        command = admission.prefix(path.parent, "refresh", grown=size)
        log = path.parent / "prs_refresh.log"
        if (size > admission.refresh_limit(path.parent, size)
                or log.is_symlink() or (log.exists() and log.stat().st_size > admission.MiB - 1024)):
            raise admission.Full("refresh")
        token = prs_refresh.command_prefix.set(command)
        try:
            yield prs_lock.child_fds(path.parent.parent)
        finally:
            prs_refresh.command_prefix.reset(token)


_writing = threading.local()


@contextmanager
def writer(uploads: Path) -> Iterator[None]:
    """A direct reservation starts service ownership even without ASGI."""
    from . import prs_lock

    prs_lock.service_owner(uploads)
    with _registry_lock(uploads):
        yield


@contextmanager
def _registry_lock(uploads: Path, *, live: bool = False) -> Iterator[None]:
    """Take service or offline authority before serializing registry changes.

    The live operator may only switch a verified active pointer. Reserve,
    clear, publication and legacy adoption still require full ownership.
    """
    from . import prs_lock

    with ExitStack() as stack:
        flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK
        if not live:
            uploads.mkdir(parents=True, exist_ok=True)
            stack.enter_context(prs_lock.volume(uploads))
            flags |= os.O_CREAT
        # The sidecar never moves with the registry. Never unlink it during cleanup.
        fd = os.open(uploads / PUBLICATION_LOCK, flags, 0o600)
        stack.callback(os.close, fd)
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise OSError("Invalid publication lock")
        prs_lock.bounded_lock(fd)
        previous = getattr(_writing, "root", None)
        _writing.root = (os.getpid(), uploads.resolve(), live)
        try:
            yield
        finally:
            _writing.root = previous


def _require_writer(uploads: Path, *, live: bool = False) -> None:
    if getattr(_writing, "root", None) != (os.getpid(), uploads.resolve(), live):
        raise BlockingIOError("Requires the uploads writer")


def _sync_directory(path: Path) -> None:
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def _write(path: Path, data: bytes) -> None:
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=".new-", delete=False) as f:
        try:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
            os.replace(f.name, path)
            _sync_directory(path.parent)
        finally:
            Path(f.name).unlink(missing_ok=True)


def _advance(uploads: Path, selected: Selection) -> None:
    # Remember initialization even if the registry is later lost after a clear.
    if not (uploads / INITIALIZED).exists():
        (uploads / INITIALIZED).touch(exist_ok=False)
    # Persist the job's directory entry before making the pointer visible.
    _sync_directory(uploads)
    _write(uploads / REGISTRY, _encode(selected))


def reserve(uploads: Path, job: str, intake: Lease | None = None) -> None:
    """Called under writer() before the first byte of a new upload."""
    from . import admission

    _require_writer(uploads)
    selected = _read_registry(uploads)
    _check(selected.state not in ("migration_required", "unavailable"))
    if selected.state == "empty" and not (uploads / REGISTRY).exists():
        _advance(uploads, Selection("empty"))
    if intake is not None:
        if admission.current(uploads / job) is not intake:
            raise BlockingIOError("Upload reservation changed")
        # Keep a prior interruption discoverable if this retry is rejected.
        if _receiving(uploads):
            os.replace(uploads / _RECEIVING, uploads / LAST_UPLOAD)
        _write(uploads / _RECEIVING, job.encode())
    else:
        _write(uploads / LAST_UPLOAD, job.encode())
        (uploads / _RECEIVING).unlink(missing_ok=True)


def _bookmark(path: Path) -> str | None:
    try:
        if path.is_symlink() or not path.is_file():
            return None
        with path.open("rb") as f:
            job = f.read(129).decode("ascii")
        return job if _JOB.fullmatch(job) else None
    except (OSError, UnicodeError):
        return None


def _receiving(uploads: Path) -> str | None:
    job = _bookmark(uploads / _RECEIVING)
    if job is not None and _ID.fullmatch(job):
        directory = uploads / job
        # No worker can build a result before the pending marker is promoted.
        if (not directory.is_symlink() and directory.is_dir()
                and not (directory / "result.sqlite").exists()):
            return job
    return None


def finish_intake(directory: Path, *, accepted: bool) -> None:
    """Only the live intake may move its progress pointer, never the active registry."""
    from . import admission, prs_lock

    uploads = directory.parent
    prs_lock.service_owner(uploads)
    if not admission.current(directory) or _bookmark(uploads / _RECEIVING) != directory.name:
        raise OSError("Upload reservation changed")
    # The unique intake lease excludes cleanup and other submissions. Either
    # name of the synced marker is readable if the owner dies during a rename.
    if accepted:
        os.replace(uploads / _RECEIVING, uploads / LAST_UPLOAD)
    else:
        (uploads / _RECEIVING).unlink()


def last_upload(uploads: Path) -> str | None:
    return _receiving(uploads) or _bookmark(uploads / LAST_UPLOAD)


def clear(uploads: Path) -> None:
    """Called under writer() before deleting job files."""
    _require_writer(uploads)
    _advance(uploads, Selection("cleared", uuid.uuid4().hex))
    (uploads / _RECEIVING).unlink(missing_ok=True)
    (uploads / LAST_UPLOAD).unlink(missing_ok=True)


def _switch(uploads: Path, job: str, *, publishing: bool, adopt_legacy: bool = False,
            live: bool = False) -> Selection:
    _require_writer(uploads, live=live)
    if live:
        _check(not publishing and not adopt_legacy and resolve(uploads).state == "active")
    _check(bool(_JOB.fullmatch(job)))
    path = uploads / job / "result.sqlite"
    _check(path.is_file() and not path.is_symlink() and not path.parent.is_symlink())
    previous = _read_registry(uploads)
    if publishing:
        if previous.state == "migration_required":
            # A standalone first build may have staged the only job without
            # going through the web submission endpoint.
            _check(not any(p.is_dir() and p.name != job for p in uploads.iterdir()))
        _check(previous.state != "unavailable")

    from . import admission

    inode = path.stat().st_ino
    with closing(_open(path, "ro" if live else "rw")) as db, db:
        if publishing and admission.current(path.parent):
            admission.recheck(path.parent)
            pages = admission.limits.database // db.execute("PRAGMA page_size").fetchone()[0]
            if not pages or db.execute(f"PRAGMA max_page_count={pages}").fetchone()[0] > pages:
                raise admission.Full("result database")
        if not live:
            db.execute("PRAGMA synchronous=FULL")
            db.execute("BEGIN IMMEDIATE")
        else:
            db.execute("BEGIN")
        require_genome_schema(db)
        require_storage_build(db)
        stamp, pid, bound_job = _identity(db)
        if publishing:
            if stamp != "pending" or pid is not None or bound_job is not None:
                raise RuntimeError("expected a pending result before publication")
            if previous.state == "migration_required":
                _advance(uploads, Selection("empty"))
            db.execute("UPDATE meta SET value=? WHERE key='published_ns'", (str(time.time_ns()),))
        else:
            _check(_complete(stamp))
            if previous.job_id == job:
                _check(previous.publication_id == pid)
        if publishing or (adopt_legacy and pid is None and bound_job is None):
            if not publishing:
                # A legacy result cannot attest to optional output completion.
                db.execute("DELETE FROM meta WHERE key='literature_v1'")
            pid = uuid.uuid4().hex
            db.executemany("INSERT INTO meta VALUES (?,?)",
                           [("publication_id", pid), ("publication_job", job)])
        else:
            _check(isinstance(pid, str) and bool(_ID.fullmatch(pid)) and bound_job == job)

    # A kill here leaves a complete result for explicit recovery and no switch.
    selected = Selection("active", uuid.uuid4().hex, str(path), job, pid, inode)
    with closing(selected.connect(timeout=_PROBE_TIMEOUT)) as reader:
        _check(reader.execute("PRAGMA quick_check(1)").fetchone()[0] == "ok")
        _sync_directory(path.parent)
        selected._verify_file(path)
        if publishing:
            admission.recheck(path.parent)
        _advance(uploads, selected)
    return selected


def publish(job_dir: Path) -> Selection:
    with _registry_lock(job_dir.parent):
        return _switch(job_dir.parent, job_dir.name, publishing=True)


def activate(uploads: Path, job: str, *, adopt_legacy: bool = False, live: bool = False) -> Selection:
    with _registry_lock(uploads, live=live):
        return _switch(uploads, job, publishing=False, adopt_legacy=adopt_legacy, live=live)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("activate", "rollback"))
    parser.add_argument("job_id")
    parser.add_argument("--uploads", type=Path, default=Path(__file__).resolve().parents[1] / "uploads")
    parser.add_argument("--live", action="store_true",
                        help="switch a healthy active registry to an already published result")
    parser.add_argument("--adopt-legacy", action="store_true")
    args = parser.parse_args()
    if args.adopt_legacy and args.action != "activate":
        parser.error("Use activate to adopt a legacy result.")
    try:
        selected = activate(args.uploads, args.job_id, adopt_legacy=args.adopt_legacy, live=args.live)
    except (GenoscopeError, sqlite3.Error, OSError) as exc:
        parser.error(f"Cannot confirm activation. Verify the active selection. {exc}")
    print(f"Active upload {selected.job_id}, generation {selected.generation}")
    if os.getenv("GENOME_DB"):
        print("GENOME_DB overrides the uploads registry for this environment.")


if __name__ == "__main__":
    main()
