"""VCF allele decoding and split observations shared by readers and builders."""

import re
from collections.abc import Iterable, Sequence

SNV_BASES_SQL = "('A','C','G','T','a','c','g','t')"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
PLACEHOLDER_ALTS = {".", "<NON_REF>", "<*>"}


def gt_alleles(gt: str | None, ref: str, alt: str | None) -> list[str] | None:
    """User's called alleles: gt '0/1' + ref C alt T -> ['C','T']. None on no-call
    ('./.'), missing gt, or an index outside ref/alt."""
    if not gt:
        return None
    pool = [ref] + (alt.split(",") if alt else [])
    out = []
    for i in re.split(r"[/|]", gt.strip()):
        # VCF indices are unsigned decimal digits. Python would otherwise
        # resolve -1 to the last ALT and accept signed or non-ASCII input.
        if not i.isascii() or not i.isdigit():
            return None
        try:
            out.append(pool[int(i)])
        except (ValueError, IndexError):
            return None
    return out


def replaced_span(pos: int, ref: str, gt: str | None) -> tuple[int, int] | None:
    """The bases after the first one that a called ALT removes or replaces.

    A site inside them usually has no row of its own. The person does not carry
    the reference there, however deeply the region was read.
    """
    if len(ref) < 2 or not re.search("[1-9]", gt or ""):
        return None
    return pos + 1, pos + len(ref) - 1


def resolved_pair(
    records: Iterable[tuple[str, str | None, Sequence[str] | None]],
) -> tuple[str, str] | None:
    """Reconcile co-located (REF, ALT, decoded alleles) before grading evidence.

    A split 0/0 excludes only the ALTs on that row. It can coexist with a
    different called ALT. Concordant duplicates count once, and two distinct
    non-reference pairs cannot be reassembled into a trustworthy genotype.
    """
    refs: set[str] = set()
    unused: set[str] = set()
    calls: set[tuple[str, str]] = set()
    for ref, alt, alleles in records:
        if not alleles or len(alleles) != 2:
            return None
        ref = ref.upper()
        refs.add(ref)
        first, second = sorted(a.upper() for a in alleles)
        pair = first, second
        if pair == (ref, ref):
            unused.update((alt or "").upper().split(","))
        else:
            calls.add(pair)
    if len(refs) != 1 or len(calls) > 1:
        return None
    ref = refs.pop()
    if not calls:
        return ref, ref
    pair = calls.pop()
    if any(a != ref and a in unused for a in pair):
        return None
    return pair
