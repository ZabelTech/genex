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
        super().__init__(errno.ENOSPC, f"Insufficient {area} capacity")


def storage_fault(error: BaseException) -> bool:
    return (getattr(error, "errno", None) in (errno.ENOSPC, errno.EDQUOT, errno.EFBIG, errno.EIO)
            or getattr(error, "sqlite_errorcode", 0) & 255 in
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
    if fs.f_files <= 0 or fs.f_frsize <= 0 or min(fs.f_bavail, fs.f_favail) < 0:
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
        size = count = jobs = 0
        pending = None
        growth = None
        for other in leases:
            if other.key == self.key and other.managed:
                if other.kind == "upload":
                    pending = other.directory
                    size += limits.job
                    count += limits.files
                    jobs += 1
                elif other.kind == "refresh":
                    growth = other.directory
                    size += limits.refresh
                    count += 128
        with os.scandir(self.root) as entries:
            for entry in entries:
                if entry.is_symlink():
                    raise OSError("Unexpected upload link")
                if not entry.is_dir(follow_symlinks=False):
                    continue
                path = Path(entry.path)
                if path == pending:
                    continue
                jobs += 1
                used, files = inventory(path, self.key[0])
                if path == growth and (used + limits.refresh > limits.job or files + 128 > limits.files):
                    raise Full("refresh")
                size += used
                count += files
                if jobs > limits.jobs:
                    raise Full("retention")
        if jobs > limits.jobs or size > limits.retained or count > limits.inodes:
            raise Full("retention")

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
    return lease if lease and lease.directory == directory else None
