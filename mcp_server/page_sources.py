"""Private state for comparing complete, ordered tool results across page requests."""

from __future__ import annotations

import hashlib
import json
import sqlite3
from collections.abc import Iterable, Iterator
from contextlib import closing, contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from pathlib import Path

from . import config, prs_store, trait_panel
from .coverage import coverage_metadata
from .errors import GenoscopeError, NotFound, ReconnectRequired
from .sqlite_checks import has_table


PRS_POLICY_VERSION = 5  # Many unread weights are judged by their likely range.
PGX_POLICY_VERSION = 2  # A deleted defining site is undetermined.


def ordered_digest(keys: Iterable[object]) -> bytes:
    """Hash identities before slicing, including their order and multiplicity."""
    encoded = json.dumps(list(keys), separators=(",", ":")).encode()
    return hashlib.blake2s(encoded, digest_size=16).digest()


def _stamp(path: str | Path | None) -> str | None:
    if path:
        try:
            return config.catalog_sig(str(path))
        except OSError:
            pass
    return None


def _database(path: str | Path | None) -> tuple[str | None, str | None]:
    # An uncheckpointed SQLite commit can leave the main file untouched.
    # A read-only SELECT can create a zero-byte WAL and closing a writable
    # connection can remove it. Neither event changes the query.
    main = _stamp(path)
    if path and main:
        try:
            wal = Path(f"{Path(path).resolve()}-wal").stat()
            if wal.st_size:
                # Leave out the ctime. As root, SQLite resets the owner of the
                # WAL whenever a reader opens it, and that alone changes it.
                return main, f"{wal.st_dev}:{wal.st_ino}:{wal.st_size}:{wal.st_mtime_ns}"
        except (OSError, RuntimeError):
            pass
    return main, None


class InvalidContinuation(GenoscopeError):
    error_type = "invalid_continuation"

    def __init__(self) -> None:
        super().__init__(
            "Missing, stale or mismatched page continuation.", entity="continuation",
            suggestion="Discard previous pages. Restart from the first page and follow "
                       "more_results exactly.")


@dataclass(frozen=True)
class CatalogVersion:
    path: str
    stamp: tuple[str | None, str | None]

    @classmethod
    def capture(cls, path: str) -> CatalogVersion:
        if path:
            try:
                path = str(Path(path).resolve())
            except (OSError, RuntimeError):
                path = str(Path(path).absolute())
        return cls(path, _database(path))


@dataclass
class CatalogReads:
    versions: dict[str, CatalogVersion]
    changed: bool = False

    def open(self, label: str, configured_path: str) -> sqlite3.Connection:
        version = self.versions.get(label)
        if version is None:
            return config.open_catalog(label, configured_path)
        path = version.path
        if _database(path) != version.stamp:
            self.changed = True
            raise InvalidContinuation()
        # A session-local corpus must still pass its permission/identity checks
        # on each lookup, even when it was available at bind.
        if label == "pubmed" and not configured_path:
            path = ""
        # Absence is a bound view too. Never open a file that appears in
        # the gap between this check and SQLite's open.
        if version.stamp[0] is None:
            path = ""
        try:
            db = config.open_catalog(label, path)
        except Exception:
            if _database(path) != version.stamp:
                self.changed = True
            raise
        try:
            db.execute("BEGIN")
            db.execute("SELECT rootpage FROM sqlite_schema LIMIT 1").fetchone()
            opened = db.execute("PRAGMA database_list").fetchone()[2]
            if opened != path or _database(path) != version.stamp:
                self.changed = True
                raise InvalidContinuation()
            return db
        except BaseException:
            db.close()
            if _database(path) != version.stamp:
                self.changed = True
            raise


@dataclass
class MirrorRead:
    """Open the resolved target lazily and hold one SQLite transaction per deck."""
    db: sqlite3.Connection | None = None
    outcome: str = "skipped"
    conflict: bool = False
    failure: Exception | None = None

    def connection(self) -> sqlite3.Connection:
        if self.failure:
            raise self.failure
        if self.db is not None:
            return self.db
        try:
            self.db = config.connect_ro("gwas")
        except Exception as exc:
            self.failure = exc
            raise
        return self.db

    def observe(self, state: str) -> None:
        if self.outcome not in ("skipped", state):
            self.conflict = True
        self.outcome = state

    def close(self) -> None:
        if self.db is not None:
            self.db.close()
            self.db = None


_mirror = ContextVar[MirrorRead | None]("discovery_mirror", default=None)


@contextmanager
def mirror_scope(read: MirrorRead | None) -> Iterator[None]:
    token = _mirror.set(read)
    try:
        yield
    finally:
        _mirror.reset(token)


@contextmanager
def mirror_worker() -> Iterator[None]:
    # The sync worker owns closure even if its awaiting coroutine is cancelled.
    try:
        yield
    finally:
        if read := _mirror.get():
            read.close()


@contextmanager
def mirror_connection() -> Iterator[sqlite3.Connection]:
    read = _mirror.get()
    if read is None:
        with closing(config.connect_ro("gwas")) as db:
            yield db
        return
    try:
        yield read.connection()
    except NotFound:
        read.observe("absent")
        raise
    except Exception:
        read.observe("unreadable")
        raise
    else:
        read.observe("readable")


def _catalogs(name: str, lens: str, scores: bool) -> tuple[object, ...]:
    inputs = config.current_inputs()
    stamps: list[object] = []
    if name in ("search_literature", "list_vocabulary"):
        corpus = inputs.corpus
        stamps.append((_database(corpus.path), corpus.permitted()))
    if name == "search_literature":
        manifest = inputs.manifest
        stamps.append((_database(manifest.path), manifest.permitted()))
    if name == "clinical_variants":
        stamps.append(_database(config.clinvar_db_path()))
    if name == "discover" and lens in ("highlights", "actionable", "fun"):
        # Equal ranking and IDs can conceal a replacement of inferred evidence.
        if inputs.selected.state in ("active", "direct"):
            try:
                with closing(config.connect_ro("genome")) as db:
                    stamps.append(coverage_metadata(db) if has_table(db, "callable_regions") else None)
            except GenoscopeError:
                # The pinned inode can disappear between dispatch and the
                # final page check. Preserve the session's reconnect contract.
                if inputs.selected.generation != config.resolve_selection().generation:
                    raise ReconnectRequired() from None
                raise
    if name == "discover" and lens in ("highlights", "actionable"):
        stamps.append(("pgx_policy", PGX_POLICY_VERSION))
    if scores:
        stamps.append(("prs_policy", PRS_POLICY_VERSION))
        stamps.extend((_database(config.prs_db_path()), _database(config.prs_performance_db_path())))
    return tuple(stamps)


@dataclass(frozen=True)
class PageSources:
    catalogs: tuple[object, ...]
    documents: dict[str, config.CatalogText]
    versions: dict[str, CatalogVersion]
    revision: str | None
    genome: tuple[str | None, str | None]

    @classmethod
    def capture(cls, name: str, lens: str) -> PageSources:
        scores = name == "polygenic_scores" or (
            name == "discover" and lens in ("highlights", "polygenic_extremes"))
        # Detect changes across a single read. Between requests, a PRS-only
        # commit must not break traversal of unrelated findings on this genome.
        genome = (_database(config.genome_db_path())
                  if name in ("discover", "polygenic_scores", "query_findings", "clinical_variants")
                  else (None, None))
        catalogs = _catalogs(name, lens, scores)
        paths = []
        if name in ("discover", "clinical_variants"):
            from . import clinical
            paths.append(clinical.ACMG_PATH)
        if name == "discover" and lens in ("highlights", "actionable", "fun"):
            paths.append(trait_panel.PANEL_PATH)
        if name == "discover" and lens in ("highlights", "actionable"):
            from . import pgx
            paths.append(pgx.PANEL_PATH)
        documents = {p: config.CatalogText.read(p) for p in paths}
        catalogs += tuple((p, doc.error, doc.digest) for p, doc in documents.items())
        versions = {}
        if name in ("query_findings", "discover"):
            versions["snpedia"] = CatalogVersion.capture(config.snpedia_db_path())
            if name == "query_findings" or lens != "polygenic_extremes":
                versions["pubmed"] = CatalogVersion.capture(config.pubmed_db_path())
        if name == "discover" and lens in ("surprising", "risks", "good_news", "highlights"):
            versions["gwas"] = CatalogVersion.capture(config.gwas_db_path())
        catalogs += tuple((label, v.path, v.stamp) for label, v in versions.items())
        return cls(catalogs, documents, versions, prs_store.current_revision() if scores else None, genome)
