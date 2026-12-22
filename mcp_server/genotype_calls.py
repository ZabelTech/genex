"""Catalog genotype resolution, strand comparison and per-variant frequencies."""

import sqlite3
from collections.abc import Collection, Iterable
from contextlib import closing
from typing import TypedDict

from . import config, frequencies
from .call_quality import low_confidence
from .genotypes import COMPLEMENT, PLACEHOLDER_ALTS as PLACEHOLDER_ALTS, gt_alleles
from .loci import CalledRow, resolve_rows


class _GenotypeRow(TypedDict):
    gt: str | None
    ref: str
    alt: str | None


class _VariantRow(TypedDict):
    chrom: str
    pos: int
    ref: str
    alt: str | None


def alleles_match(
    user: Iterable[str], a1: str | None, a2: str | None, orientation: str | None,
) -> bool:
    """True iff the user's plus-strand genotype equals the SNPedia genotype {a1,a2}
    normalised to the plus strand via SNPedia's StabilizedOrientation: when the
    rsID's orientation is 'minus', SNPedia's single-base alleles are
    reverse-complemented to the plus strand before comparison; 'plus' or unknown →
    compared directly. Being deterministic, this handles palindromic A/T and C/G
    SNPs correctly — no homozygote false positives — and matches genuine strand
    flips where orientation is known (no false negatives). Indels / multi-base
    alleles are compared directly (complement undefined). A one-copy call matches
    the page of that copy, 'Rs6152(A)' on chrX, and the page of two equal ones."""
    u = sorted(x.upper() for x in user)
    sn = sorted(a.upper() for a in (a1, a2) if a)
    if orientation == "minus" and all(a in COMPLEMENT for a in sn):
        sn = sorted(COMPLEMENT[a] for a in sn)
    return u == sn or len(u) == 1 and sn == u * 2


def resolved_genotypes(
    rsids: Collection[str], *, ambiguous: set[str] | None = None,
) -> dict[str, CalledRow]:
    """Catalog rsID -> matched genome row, shared by findings, ancestry and genosets."""
    if not rsids:
        return {}
    with closing(config.connect_ro("snpedia")) as sn, closing(config.connect_ro("genome")) as gn:
        return resolve_rows(sn, gn, rsids, gt_alleles, low_confidence, ambiguous)


def plus_genotype(row: sqlite3.Row | _GenotypeRow) -> str | None:
    """Return the sorted plus-strand alleles, or None for an undecodable call.
    None for one copy too, because population tables list pairs."""
    al = gt_alleles(row["gt"], row["ref"], row["alt"])
    return ";".join(sorted(a.upper() for a in al)) if al and len(al) == 2 else None


def user_plus_genotypes(rsids: Collection[str]) -> dict[str, str | None]:
    """Canonical rsID -> sorted plus-strand genotype. Omit unresolved calls."""
    return {rs: plus_genotype(row) for rs, row in resolved_genotypes(rsids).items()}


def row_frequencies(
    c: sqlite3.Connection, rows: Collection[sqlite3.Row | _VariantRow],
) -> dict[tuple[str, int, str, str | None], dict[str, object]]:
    """{(chrom,pos,ref,alt): frequency dict} for the stored rows; a database error in the
    frequency tables degrades every record to `not_built` and never fails the tool."""
    try:
        state = frequencies.freq_state(c)
        return {(v["chrom"], v["pos"], v["ref"], v["alt"]): (
            frequencies.not_built_result() if state is None else
            frequencies.lookup_frequency(c, v["chrom"], v["pos"], v["ref"], v["alt"],
                                         state=state)) for v in rows}
    except sqlite3.Error:
        return {(v["chrom"], v["pos"], v["ref"], v["alt"]): frequencies.not_built_result(
            "allele frequencies could not be read for this genome") for v in rows}
