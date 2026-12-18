"""Indexed resolution of SNPedia markers to one diploid call per catalog rsID."""

import sqlite3
from collections import defaultdict
from collections.abc import Callable, Collection, Iterable, Iterator, Sequence
from typing import TypeVar

from .coverage import chrom_aliases, chrom_key

_Item = TypeVar("_Item", int, str)
_Allele = tuple[str, str]
_Sites = defaultdict[str, defaultdict[int, defaultdict[str, set[_Allele]]]]
_DecodeAlleles = Callable[[str | None, str, str], Sequence[str] | None]
_LowConfidence = Callable[[object, object, object], bool]
_QualityKey = tuple[bool, bool, bool, int | None, bool, int | None, str, str, str]


def _batches(items: Iterable[_Item], size: int = 900) -> Iterator[tuple[list[_Item], str]]:
    items = sorted(items)
    for start in range(0, len(items), size):
        chunk = items[start:start + size]
        yield chunk, ",".join("?" * len(chunk))


def _placements(sn: sqlite3.Connection, gn: sqlite3.Connection, rsids: Collection[str]) -> _Sites:
    """Group catalog alleles by normalized position. Without a catalog location the
    stored rsID identifies the site, but other rows there can still be split siblings.
    """
    sites: _Sites = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    unplaced = set(rsids)
    if sn.execute("SELECT 1 FROM sqlite_master WHERE type='table' "
                  "AND name='snpedia_loci'").fetchone():
        for chunk, marks in _batches(rsids):
            for rs, chrom, pos, ref, alt in sn.execute(
                    "SELECT rsid,chrom,pos,ref,alt FROM snpedia_loci "
                    f"WHERE rsid IN ({marks})", chunk):
                sites[chrom_key(chrom)][int(pos)][rs].update(
                    ((ref or "").upper(), a.upper()) for a in (alt or "").split(","))
                unplaced.discard(rs)
    for chunk, marks in _batches(unplaced):
        for rs, chrom, pos, ref, alt in gn.execute(
                f"SELECT rsid,chrom,pos,ref,alt FROM variants WHERE rsid IN ({marks})", chunk):
            sites[chrom_key(chrom)][int(pos)][rs].update(
                ((ref or "").upper(), a.upper()) for a in (alt or "").split(","))
    return sites


def _one_call(
    rows: Iterable[sqlite3.Row],
    records: set[_Allele],
    gt_alleles: _DecodeAlleles,
    low_confidence: _LowConfidence,
) -> sqlite3.Row | None:
    """Return one observed row. A 0/0 for an unused ALT is evidence only when
    no non-reference allele was called. Distinct non-reference calls cannot be
    reconstructed safely without their original multiallelic record.
    """
    calls: dict[tuple[str, tuple[str, ...]], sqlite3.Row] = {}
    unused: set[str] = set()
    for row in rows:
        ref: str = (row["ref"] or "").upper()
        alt: str = (row["alt"] or "").upper()
        compatible = any((ref, a) in records for a in alt.split(","))
        if not compatible:
            # An unrelated anchored indel can coexist with a SNP. Another SNP at
            # this position, even under a different rsID, may be the other ALT.
            if not (len(ref) == len(alt) == 1 and
                    any(r == ref and len(a) == 1 for r, a in records)):
                continue
        gt: str | None = row["gt"]
        if "-" in (gt or ""):
            return None
        alleles = gt_alleles(gt, ref, alt)
        if not alleles or len(alleles) != 2 or any(
                not a or a in (".", "*") or a.startswith("<") for a in alleles):
            return None
        pair = tuple(sorted(alleles))
        if any(a != ref and (ref, a) not in records for a in pair):
            return None
        if not compatible:
            continue
        if pair == (ref, ref):
            unused.update(alt.split(","))
        # Identical observations yield one call, keeping the weakest evidence.
        key = (ref, pair)
        if key not in calls or _quality_key(row, low_confidence) < _quality_key(calls[key], low_confidence):
            calls[key] = row
    if len(calls) > 1:
        refs = {ref for ref, _ in calls}
        if len(refs) != 1:
            return None
        # A reference row for the very same ALT contradicts a called copy.
        if any(a in unused for ref, pair in calls for a in pair if a != ref):
            return None
        reference = refs.pop()
        calls.pop((reference, (reference, reference)), None)
    return next(iter(calls.values())) if len(calls) == 1 else None


def _quality_key(row: sqlite3.Row, low_confidence: _LowConfidence) -> _QualityKey:
    dp: int | None = row["dp"]
    gq: int | None = row["gq"]
    filt: object = row["filter"]
    return (not low_confidence(dp, gq, filt), filt in (None, "PASS"),
            gq is None, gq, dp is None, dp,
            row["chrom"], row["alt"] or "", row["rsid"] or "")


def resolve_rows(
    sn: sqlite3.Connection,
    gn: sqlite3.Connection,
    rsids: Collection[str],
    gt_alleles: _DecodeAlleles,
    low_confidence: _LowConfidence,
    ambiguous: set[str] | None = None,
) -> dict[str, sqlite3.Row]:
    """Batch indexed lookups by chromosome and position, retaining only one
    unambiguous placement per rsID. Never choose between loci by SQLite row order.
    """
    sites = _placements(sn, gn, rsids)
    resolved: dict[str, sqlite3.Row] = {}
    blocked: set[str] = set()
    for chrom, positions in sites.items():
        names = chrom_aliases(chrom)
        ph = ",".join("?" * len(names))
        for chunk, marks in _batches(positions, 900 - len(names)):
            rows: defaultdict[int, list[sqlite3.Row]] = defaultdict(list)
            for row in gn.execute("SELECT chrom,pos,ref,alt,gt,filter,dp,gq,rsid FROM variants "
                                  f"WHERE chrom IN ({ph}) AND pos IN ({marks})", [*names, *chunk]):
                rows[int(row["pos"])].append(row)
            for pos, variants in rows.items():
                for rs, records in positions[pos].items():
                    call = _one_call(variants, records, gt_alleles, low_confidence)
                    if call is None or rs in resolved or rs in blocked:
                        resolved.pop(rs, None)
                        blocked.add(rs)
                    else:
                        resolved[rs] = call
    if ambiguous is not None:
        ambiguous.update(blocked)
    return resolved
