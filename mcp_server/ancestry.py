"""Ancestry estimates with follow-up calls for the available local sources."""

from __future__ import annotations

import asyncio
import sqlite3
from contextlib import closing

from . import ancestry_inference, availability, config, prs_store
from .schemas import AncestryOut


async def infer_ancestry() -> AncestryOut:
    return await asyncio.to_thread(_infer_ancestry_hooked)


def _infer_ancestry_hooked() -> AncestryOut:
    out = ancestry_inference.infer_population()
    pop = out.superpopulation
    if pop:
        has_gt = availability.has_genotype_attrs()
        if has_gt:
            out.next.append(f"query_findings(population={pop!r})")
            # the ancestry hooks exist to show RARITY, which the new default lens no
            # longer foregrounds, so they name the lens that does (claim-evidence §11)
            out.next.append(f"discover(lens='surprising', population={pop!r})")
        if _has_precomputed_prs():
            out.next.append(f"polygenic_scores(population={pop!r})")
    return out


def _has_precomputed_prs() -> bool:
    """prs.db present AND prs_precomputed rows in the genome for the served catalog.
    prs.db first: catalog_sig does a bare os.stat and would raise on an absent file.
    The same signature the score reader queries with (`prs_store.precompute_sig`, catalog +
    scoring version) — a bare `config.catalog_sig` would never match a stamped row, so the
    hint would vanish on every genome."""
    def check() -> bool:
        with closing(config.connect_ro("prs")):
            pass
        with closing(config.connect_ro("genome")) as gn:
            sig = prs_store.precompute_sig(config.prs_db_path())
            try:
                return gn.execute(prs_store.PRECOMPUTED_SQL + " LIMIT 1", (sig,)).fetchone() is not None
            except sqlite3.OperationalError:
                return False
    return bool(availability.hint("prs_precomputed", check))
