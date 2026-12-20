"""One private SQLite backup per request, including conditional range requests.

Budget page_count * page_size on the upload volume per concurrent download,
plus room for SQLite journals and writes during the backup. A transfer holds
only an unlinked file, never a transaction on the live genome.
"""
from __future__ import annotations

import asyncio
import errno
import fcntl
import hashlib
import io
import os
import re
import shutil
import sqlite3
import tempfile
from contextlib import ExitStack, closing, suppress
from pathlib import Path
from threading import Event
from typing import BinaryIO, cast
from urllib.parse import quote

import anyio
from starlette.datastructures import Headers
from starlette.responses import JSONResponse, Response
from starlette.types import Receive, Scope, Send

from mcp_server import admission, prs_lock, prs_store, publication
from mcp_server.errors import GenoscopeError

_PREFIX = ".sqlite-export-"
_CHUNK = 1024 * 1024


def scores_available(source: Path) -> bool:
    """Only advertise a snapshot whose embedded scores have verifiable coverage."""
    try:
        with closing(sqlite3.connect(source.resolve().as_uri() + "?mode=ro", uri=True, timeout=0.25)) as db:
            db.execute("BEGIN")
            prs_store.require_exportable_scores(db)
        return True
    except (OSError, sqlite3.Error, GenoscopeError):
        return False


def recover(uploads: Path) -> None:
    """Sweep interrupted builds. Another worker may still be preparing a copy."""
    prs_lock.service_owner(uploads)
    for job in uploads.iterdir():
        if job.is_symlink() or not job.is_dir():
            continue
        try:
            fd = os.open(job, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
            try:
                fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
                for scratch in job.glob(_PREFIX + "*"):
                    if not scratch.is_symlink() and scratch.is_dir():
                        shutil.rmtree(scratch)
            finally:
                os.close(fd)
        except (FileNotFoundError, BlockingIOError):
            continue


def _check(condition: bool) -> None:
    if not condition:
        raise sqlite3.DatabaseError("Invalid SQLite snapshot")


def _backup(source: sqlite3.Connection, path: Path, stop: Event) -> None:
    size = source.execute("PRAGMA page_size").fetchone()[0]
    pages = source.execute("PRAGMA page_count").fetchone()[0]
    if shutil.disk_usage(path.parent).free < pages * size:
        raise OSError(errno.ENOSPC, "Insufficient space")

    def progress(status: int, remaining: int, total: int) -> None:
        # Python otherwise retries BUSY/LOCKED forever.
        _check(not stop.is_set() and status not in (sqlite3.SQLITE_BUSY, sqlite3.SQLITE_LOCKED))

    with closing(sqlite3.connect(path)) as target:
        source.backup(target, pages=256, progress=progress)
        _check(target.execute("PRAGMA journal_mode=DELETE").fetchone() == ("delete",))


def _resume(headers: Headers, etag: str, size: int) -> tuple[int, int] | None:
    """Honor one byte range with the exact strong validator. End is exclusive."""
    ranges = headers.getlist("range")
    if len(ranges) != 1 or headers.getlist("if-range") != [etag]:
        return None
    match = re.fullmatch(r"bytes=([0-9]{0,20})-([0-9]{0,20})", ranges[0], re.I)
    if not match or not any(match.groups()):
        return None
    left, right = match.groups()
    if not left:
        return max(0, size - int(right)), size
    return int(left), min(size, int(right) + 1) if right else size


class _Snapshot(io.BufferedReader):
    def __init__(self, path: Path, stack: ExitStack) -> None:
        super().__init__(io.FileIO(path, "rb"))
        self._guards = stack.pop_all()

    def close(self) -> None:
        try:
            super().close()
        finally:
            self._guards.close()


class SQLiteDownload(Response):
    """Pin the approved file now. Allocate scratch only when ASGI consumes it."""

    def __init__(self, source: Path, media_type: str, filename: str) -> None:
        super().__init__(media_type=media_type)
        self.source = source
        self.identity = publication.upload_identity(source)
        value = quote(filename)
        name = f"filename*=utf-8''{value}" if value != filename else f'filename="{value}"'
        self.headers["content-disposition"] = f"attachment; {name}"
        self.headers["cache-control"] = "private, no-store"
        self.headers["accept-ranges"] = "bytes"

    def _prepare(self, stop: Event) -> tuple[BinaryIO, str]:
        job = self.source.parent
        prs_lock.service_owner(job.parent)
        with ExitStack() as stack:
            stack.enter_context(prs_lock.job_lock(job, exclusive=False))
            uri = self.source.resolve().as_uri() + "?mode=ro"
            with closing(sqlite3.connect(uri, uri=True, timeout=0.25)) as db:
                db.execute("BEGIN")
                self.identity.verify_copy(db)
                prs_store.require_exportable_scores(db)
                pages = db.execute("PRAGMA page_count").fetchone()[0]
                image = pages * db.execute("PRAGMA page_size").fetchone()[0]
                lease = stack.enter_context(
                    admission.hold(job.parent, "export", image=image, directory=job))
                with tempfile.TemporaryDirectory(dir=job, prefix=_PREFIX) as scratch:
                    path = Path(scratch) / "snapshot.sqlite"
                    lease.check()
                    _backup(db, path, stop)
                    db.rollback()
                    # Reopen only the main file. A sidecar must never be needed.
                    with closing(sqlite3.connect(path.as_uri() + "?immutable=1", uri=True)) as copy:
                        self.identity.verify_copy(copy)
                        prs_store.require_exportable_scores(copy)
                        copy.set_progress_handler(stop.is_set, 10000)
                        _check(copy.execute("PRAGMA integrity_check(1)").fetchall() == [("ok",)])
                    digest = hashlib.sha256()
                    with path.open("rb") as stream:
                        while block := stream.read(_CHUNK):
                            _check(not stop.is_set())
                            digest.update(block)
                    _check(publication.upload_identity(self.source) == self.identity and not stop.is_set())
                    return cast(BinaryIO, _Snapshot(path, stack)), f'"{digest.hexdigest()}"'

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        stop = Event()

        async def watch() -> None:
            while (await receive())["type"] != "http.disconnect":
                await asyncio.sleep(0)
            stop.set()

        watcher = asyncio.create_task(watch())
        try:
            try:
                stream, etag = await anyio.to_thread.run_sync(self._prepare, stop)
            except (OSError, sqlite3.Error, GenoscopeError) as exc:
                if not stop.is_set():
                    if isinstance(exc, BlockingIOError):
                        status, detail = 409, "Download busy. Wait for the current download to finish."
                    elif admission.storage_fault(exc):
                        status, detail = 507, "Snapshot limit reached. Check database size, free space and inodes."
                    else:
                        status, detail = 503, "Cannot prepare SQLite download. Please retry."
                    error = JSONResponse({"detail": detail}, status_code=status)
                    await error(scope, receive, send)
                return
            with stream:
                if not stop.is_set():
                    await self._send(stream, etag, stop, scope, receive, send)
        finally:
            stop.set()
            watcher.cancel()
            with suppress(asyncio.CancelledError):
                await watcher

    async def _send(self, stream: BinaryIO, etag: str, stop: Event,
                    scope: Scope, receive: Receive, send: Send) -> None:
        self.headers["etag"] = etag
        size = os.fstat(stream.fileno()).st_size
        start, end = 0, size
        span = _resume(Headers(scope=scope), etag, size)
        if span is not None:
            start, end = span
            if start >= end:
                await Response(status_code=416, headers={
                    "content-range": f"bytes */{size}", "etag": etag})(scope, receive, send)
                return
            self.status_code = 206
            self.headers["content-range"] = f"bytes {start}-{end - 1}/{size}"
        self.headers["content-length"] = str(end - start)
        stream.seek(start)
        await send({"type": "http.response.start", "status": self.status_code,
                    "headers": self.raw_headers})
        while start < end and not stop.is_set():
            data = await anyio.to_thread.run_sync(stream.read, min(_CHUNK, end - start))
            if not data:
                raise OSError("Truncated snapshot")
            start += len(data)
            await send({"type": "http.response.body", "body": data, "more_body": start < end})
