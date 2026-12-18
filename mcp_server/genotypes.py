"""VCF allele indices and single-base complements shared by readers and builders."""

import re

SNV_BASES_SQL = "('A','C','G','T','a','c','g','t')"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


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
