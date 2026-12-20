"""Private state for comparing complete, ordered tool results across page requests."""

from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

from . import config, prs_store, trait_panel
from .coverage import coverage_metadata
from .errors import GenoscopeError, ReconnectRequired
from .sqlite_checks import has_table


PRS_POLICY_VERSION = 2  # Trait winners use exact supported fractions.
PGX_POLICY_VERSION = 1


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
            wal = Path(f"{Path(path).resolve()}-wal")
            if wal.stat().st_size:
                return main, _stamp(wal)
        except (OSError, RuntimeError):
            pass
    return main, None


def _catalogs(name: str, lens: str, scores: bool) -> tuple[object, ...]:
    inputs = config.current_inputs()
    stamps: list[object] = []
    if name in ("search_literature", "list_vocabulary", "query_findings", "discover"):
        corpus = inputs.corpus
        stamps.append((_database(corpus.path), corpus.permitted()))
    if name == "search_literature":
        manifest = inputs.manifest
        stamps.append((_database(manifest.path), manifest.permitted()))
    if name in ("query_findings", "discover"):
        stamps.append(_database(config.snpedia_db_path()))
    if name == "clinical_variants":
        stamps.extend((_database(config.clinvar_db_path()), _stamp(config.ACMG_PATH)))
    if name == "discover" and lens in ("highlights", "actionable", "fun"):
        stamps.append(_stamp(trait_panel.PANEL_PATH))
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
        stamps.append(_stamp(config.PGX_PANEL_PATH))
    if scores:
        stamps.append(("prs_policy", PRS_POLICY_VERSION))
        stamps.extend((_database(config.prs_db_path()), _database(config.prs_performance_db_path())))
    return tuple(stamps)


@dataclass(frozen=True)
class PageSources:
    catalogs: tuple[object, ...]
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
        return cls(catalogs, prs_store.current_revision() if scores else None, genome)
