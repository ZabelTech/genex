"""Finite service work, shared under the upload volume's lifetime owner.

Register promises before probing. No lock spans a stat, inventory, subprocess
or publication call. An overlapping probe sees both promises (possibly a
conservative refusal). Completed work is charged by inventory on the next
admission, including residue after a crash. Never assume a future unlink.
"""
from __future__ import annotations

import errno
import os
import sqlite3
import stat
import threading
import time
import weakref
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, fields
from pathlib import Path
from typing import Literal

MiB = 1 << 20
GiB = 1 << 30

# Per-job space reserved for reports, logs, locks and publication rollback.
_CONTROL_BYTES = 16 * MiB
_CONTROL_FILES = 32


@dataclass(frozen=True)
class Limits:
    file: int = 500 * MiB
    framing: int = MiB
    decoded: int = 4 * GiB
    line: int = MiB
    header: int = 8 * MiB
    contigs: int = 256
    idle: int = 60
    intake: int = 3600
    worker: int = 86400
    job: int = 8 * GiB
    files: int = 8192
    database: int = 2 * GiB
    scratch: int = 4 * GiB
    refresh: int = 3 * GiB
    jobs: int = 32
    retained: int = 16 * GiB
    inodes: int = 16384
    headroom: int = GiB
    spare: int = 2048

    def __post_init__(self) -> None:
        if any(type(n) is not int or n <= 0 for n in (getattr(self, f.name) for f in fields(self))):
            raise ValueError("Invalid service capacity")


limits = Limits()
Kind = Literal["upload", "refresh", "export", "clean"]
Key = tuple[int, int]
_guard = threading.Lock()
# The intake, queued/running job or streaming handle owns each live lease.
_live: weakref.WeakValueDictionary[tuple[Key, Kind], Lease] = weakref.WeakValueDictionary()


class Full(OSError):
    def __init__(self, area: str):
        self.area = area
        super().__init__(errno.ENOSPC, f"Insufficient {area} capacity")


def storage_fault(error: BaseException) -> bool:
    return (getattr(error, "errno", None) in (errno.ENOSPC, errno.EDQUOT, errno.EFBIG, errno.EIO)
            or (getattr(error, "sqlite_errorcode", 0) or 0) & 255 in
            (sqlite3.SQLITE_FULL, sqlite3.SQLITE_IOERR))


def identity(path: Path) -> Key:
    info = path.stat()
    return info.st_dev, info.st_ino


def inventory(directory: Path, device: int) -> tuple[int, int]:
    """Charge sparse, hard-linked and preallocated files conservatively."""
    size = count = 0
    todo = [directory]
    while todo:
        path = todo.pop()
        info = path.lstat()
        if info.st_dev != device:
            raise OSError("Unaccounted nested mount")
        size += max(info.st_blocks * 512, info.st_size)
        count += 1
        if stat.S_ISDIR(info.st_mode):
            for entry in path.iterdir():
                todo.append(entry)
                if len(todo) + count > limits.inodes:
                    raise Full("retention")
        elif not stat.S_ISREG(info.st_mode):
            raise OSError("Unexpected retained file type")
        if count > limits.inodes or size > limits.retained:
            raise Full("retention")
    return size, count


def probe(root: Path) -> tuple[int, int, int]:
    fs = os.statvfs(root)
    if (fs.f_files <= 0 or fs.f_frsize <= 0 or min(fs.f_bavail, fs.f_favail) < 0
            or fs.f_favail > fs.f_files or fs.f_bavail > fs.f_blocks):
        raise OSError("Unknown storage limits")
    return fs.f_bavail * fs.f_frsize, fs.f_favail, fs.f_frsize


class Lease:
    def __init__(self, root: Path, kind: Kind, *, image: int = 0,
                 directory: Path | None = None, managed: bool = True):
        self.root = root
        self.key = identity(root)
        self.kind = kind
        self.directory = directory
        self.managed = managed
        self.started = time.monotonic()
        self.image = image
        self.unit = 0

    def reserve(self) -> Lease:
        with _guard:
            if any(key == self.key and (kind == self.kind or "clean" in (kind, self.kind))
                   for key, kind in _live.keys()):
                raise BlockingIOError("Service busy")
            _live[self.key, self.kind] = self
        try:
            if self.kind != "clean":
                self.check()
        except BaseException:
            self.release()
            raise
        return self

    def release(self) -> None:
        with _guard:
            if _live.get((self.key, self.kind)) is self:
                del _live[self.key, self.kind]

    def _cost(self) -> tuple[int, int]:
        if self.kind == "upload":
            return limits.job + GiB + limits.scratch, limits.files + 8 + 1024
        if self.kind == "refresh":
            return limits.refresh + limits.scratch, 128 + 1024
        if self.kind == "export":
            return 2 * self.image + 16 * MiB, 32
        return 0, 0

    def _retention(self, leases: list[Lease]) -> None:
        size = count = jobs = control_size = control_count = 0
        pending = None
        growth = None
        for other in leases:
            if other.key == self.key and other.managed:
                if other.kind == "upload":
                    pending = other.directory.name if other.directory else None
                    size += limits.job
                    count += limits.files
                    jobs += 1
                elif other.kind == "refresh":
                    growth = other.directory.name if other.directory else None
                    size += limits.refresh
                    count += 128
        with os.scandir(self.root) as entries:
            for entry in entries:
                if entry.is_symlink():
                    raise OSError("Unexpected upload link")
                path = Path(entry.path)
                if not entry.is_dir(follow_symlinks=False):
                    # Control files and abandoned temporary replacements.
                    occupied, files = inventory(path, self.key[0])
                    control_size += occupied
                    control_count += files
                    if control_size > 15 * MiB or control_count > 120:
                        raise Full("owner control")
                    continue
                if path.name == pending:
                    continue
                jobs += 1
                used, files = inventory(path, self.key[0])
                if path.name == growth and (used + limits.refresh > limits.job or files + 128 > limits.files):
                    raise Full("refresh")
                size += used
                count += files
                if jobs > limits.jobs:
                    raise Full("retention")
        if jobs > limits.jobs or size > limits.retained or count > limits.inodes:
            raise Full("retention")

    def input_room(self, *sizes: int) -> int:
        """Check all proposed new entries, returning a hard cap for a single stream."""
        self.check()
        if self.kind != "upload" or self.directory is None:
            raise OSError("Missing upload reservation")
        used, count = (inventory(self.directory, self.key[0]) if self.directory.exists()
                       else (0, 0))
        # The job promise already counts toward retention. Preserve the same
        # work reserve as allowance(), charging every entry at block granularity.
        unit = self.unit
        available = limits.job - used - _CONTROL_BYTES - _CONTROL_FILES * unit
        blocks = sum((max(1, size) + unit - 1) // unit for size in sizes)
        if count + len(sizes) + _CONTROL_FILES > limits.files or blocks * unit > available:
            raise Full("job inputs")
        return available // unit * unit

    def check(self) -> None:
        with _guard:
            leases = list(_live.values())
        if self not in leases or identity(self.root) != self.key:
            raise OSError("Service storage changed")
        if self.kind == "export" and not 0 < self.image <= limits.database:
            raise Full("snapshot")
        if self.managed and self.kind in ("upload", "refresh"):
            self._retention(leases)
        available, inodes, self.unit = probe(self.root)
        size = limits.headroom + 16 * MiB
        count = limits.spare + 128
        for other in leases:
            if other.key[0] == self.key[0]:
                required, files = other._cost()
                # Include up to one allocation unit of slack per inode.
                size += required + files * self.unit
                count += files
        if available < size or inodes < count:
            raise Full("disk or inode")
        if self.directory and self.directory.exists():
            if identity(self.directory)[0] != self.key[0]:
                raise OSError("Job storage changed")
            if self.managed and self.kind == "upload":
                used, files = inventory(self.directory, self.key[0])
                if used > limits.job or files > limits.files:
                    raise Full("job")


@contextmanager
def hold(root: Path, kind: Kind, *, directory: Path | None = None,
         managed: bool = True, image: int = 0) -> Iterator[Lease]:
    lease = Lease(root, kind, directory=directory, managed=managed, image=image).reserve()
    try:
        yield lease
    finally:
        lease.release()


def current(directory: Path) -> Lease | None:
    key = identity(directory.parent)
    with _guard:
        lease = _live.get((key, "upload"))
        # A mount swap during work must not turn a managed job into an
        # unleased one. A resolved alias still identifies the same job.
        if not lease and any(item.directory == directory for item in _live.values()
                             if item.kind == "upload"):
            raise Full("changed root")
    if lease and lease.directory and lease.directory.name == directory.name:
        return lease
    return None


def recheck(directory: Path) -> None:
    if lease := current(directory):
        try:
            lease.check()
        except OSError as exc:
            raise Full("job storage") from exc
        timeout(directory, limits.worker)


def timeout(directory: Path, maximum: float) -> float:
    lease = current(directory)
    if lease:
        maximum = min(maximum, lease.started + limits.worker - time.monotonic())
    if maximum <= 0:
        raise TimeoutError("Worker deadline reached")
    return maximum


def allowance(directory: Path, files: int, grown: int = 0) -> int:
    """Bound each possible new or growing file, never crediting overwrites.

    A file limit counts from the start of the file. Without `grown`, the size of
    the database that the step extends, a finished whole genome is over the limit.
    """
    recheck(directory)
    dev = identity(directory)[0]
    used, count = inventory(directory, dev)
    _, _, unit = probe(directory)
    # Reserve 32 inodes and 16 MiB for control writes, reports, lock files,
    # mkdir, parent diagnostics, stamp and rollback during final publication.
    remaining = limits.job - used - _CONTROL_BYTES - unit * (files + _CONTROL_FILES)
    if files + count + _CONTROL_FILES > limits.files or remaining < files * unit:
        raise Full("job work")
    return min(limits.database, grown + remaining // files)


_STOP = 73


def refresh_limit(directory: Path, grown: int) -> int:
    # DB, WAL and SHM (or rollback journal), plus a fixed-size service log
    # allowance and empty lock sidecars. No upload log here.
    _, _, unit = probe(directory)
    return min(limits.database, grown + (limits.refresh - MiB - 128 * unit) // 3)


def prefix(directory: Path, role: str, *, articles: int = 0, grown: int = 0) -> tuple[str, ...]:
    """Serialize fixed fan-out stages. The isolated launcher enforces each cap.

    All Python steps write to the log, one DB and a rollback journal at
    most, plus a stage DB/estimated BED, lock, report and atomic replacement.
    Full text adds at most one XML per verified PMID. Annotation uses a
    single pass (no per-contig files), two BGZF/index pairs and shell scratch.
    """
    import sys

    if role == "refresh":
        cap = refresh_limit(directory, grown)
    elif role == "archive":
        cap = allowance(directory, 1)
    else:
        cap = allowance(directory, 8 + articles, grown)
        if role == "annotate":
            cap = min(cap, limits.scratch // 6)
    if cap < 4096:
        raise Full("child work")
    return (sys.executable, "-S", str(Path(__file__).resolve()), str(directory.resolve()),
            role, str(cap), str(articles))


def check_exit(status: int) -> None:
    import signal

    if status in (_STOP, -signal.SIGXFSZ, 128 + signal.SIGXFSZ):
        raise Full("child work")


def _python_child(script: str, args: list[str], directory: Path, role: str, articles: int) -> None:
    import runpy
    import site
    import sys
    import tempfile
    from typing import Any

    sys.argv = [script, *args]
    sys.path[0] = str(Path(script).parent)
    sys.dont_write_bytecode = True
    site.main()
    tempfile.tempdir = str(directory)
    connect = sqlite3.connect

    def memory_temp(*args: Any, **kwargs: Any) -> sqlite3.Connection:
        conn = connect(*args, **kwargs)
        conn.execute("PRAGMA temp_store=MEMORY")
        return conn

    sqlite3.connect = memory_temp  # type: ignore[assignment]

    def raised(code: object, offset: int, exc: BaseException) -> None:
        # Some CLI stages intentionally swallow per-record failures. A disk
        # fault anywhere in the writer is a fatal loss of containment.
        if storage_fault(exc):
            os._exit(_STOP)

    def verify(event: str, args: tuple[Any, ...]) -> None:
        nonlocal articles
        # prepare_catalogs --skip-sites may still replace SNPedia. The
        # service can probe prebuilt catalogs but may not derive them.
        if role == "catalogs" and event in ("shutil.copyfile", "os.remove", "os.rename"):
            raise PermissionError("Prebuild genosets offline")
        if role == "fulltext" and event == "open" and str(args[0]).endswith(".xml"):
            if args[2] & (os.O_WRONLY | os.O_RDWR):
                articles -= 1
                if articles < 0:
                    os._exit(_STOP)

    sys.addaudithook(verify)
    monitor = sys.monitoring
    monitor.use_tool_id(4, "service storage guard")
    monitor.register_callback(4, monitor.events.RAISE, raised)
    monitor.set_events(4, monitor.events.RAISE)
    runpy.run_path(script, run_name="__main__")


def _launch() -> None:
    """Set hard limits before exec, without unsafe preexec_fn in the server."""
    import resource
    import signal
    import sys

    directory, role, maximum, articles, *command = sys.argv[1:]
    cap = int(maximum)
    resource.setrlimit(resource.RLIMIT_FSIZE, (cap, cap))
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    for key in ("TMPDIR", "TMP", "TEMP", "SQLITE_TMPDIR"):
        os.environ[key] = directory
    if role in ("annotate", "archive"):
        # annotate_vcf.sh asks nproc for both --threads and xargs fanout.
        # Pin its tree too, in case the shell discards exported functions.
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
        os.environ["OMP_THREAD_LIMIT"] = "1"
        os.environ["BASH_FUNC_nproc%%"] = "() { echo 1; }"
        signal.signal(signal.SIGXFSZ, signal.SIG_DFL)
        signal.signal(signal.SIGPIPE, signal.SIG_DFL)
        os.execvp(command[0], command)
    _python_child(command[1], command[2:], Path(directory), role, int(articles))


if __name__ == "__main__":
    _launch()
