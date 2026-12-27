"""Ancestry estimates with follow-up calls for the available local sources."""

from __future__ import annotations

import asyncio
from . import ancestry_inference, availability, prs_store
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
    """Offer the score tool only for a complete, current cache."""
    return bool(availability.hint("prs_precomputed", prs_store.current_revision))
