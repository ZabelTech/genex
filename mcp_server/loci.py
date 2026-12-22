"""Indexed resolution of SNPedia markers to one call per catalog rsID."""

import sqlite3
from collections import defaultdict
from collections.abc import Callable, Collection, Iterable, Iterator, Sequence
from typing import TypedDict, TypeVar, cast

from .variant_identity import matched_ids
from .coverage import chrom_key, variant_chrom_aliases
from .genotypes import PLACEHOLDER_ALTS, resolved_pair
from .variant_stats import single_copy

_Item = TypeVar("_Item", int, str)
_Allele = tuple[str, str]
_Sites = defaultdict[str, defaultdict[int, defaultdict[str, set[_Allele]]]]
_DecodeAlleles = Callable[[str | None, str, str], Sequence[str] | None]
_LowConfidence = Callable[[object, object, object], bool]
_QualityKey = tuple[bool, bool, bool, int | None, bool, int | None, str, str, str, str, str]


class CalledRow(TypedDict):
    """The genome row behind a call. Two ALTs of a split record share one."""
    chrom: str
    pos: int
    ref: str
    alt: str | None
    gt: str | None
    filter: str | None
    dp: int | None
    gq: int | None
    rsid: str | None


def _batches(items: Iterable[_Item], size: int = 900) -> Iterator[tuple[list[_Item], str]]:
    items = sorted(items)
    for start in range(0, len(items), size):
        chunk = items[start:start + size]
        yield chunk, ",".join("?" * len(chunk))


def _placements(sn: sqlite3.Connection, gn: sqlite3.Connection, rsids: Collection[str]) -> _Sites:
    """Group catalog alleles by normalized position. Without a catalog location the
    verified catalog rsID identifies the site, but other rows there can still be split siblings.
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
    matched = matched_ids(gn)
    for chunk, marks in _batches(unplaced):
        for rs, chrom, pos, ref, alt in gn.execute(
                f"SELECT m.rsid,v.chrom,v.pos,v.ref,v.alt FROM ({matched}) m "
                f"JOIN variants v ON v.rowid=m.variant_id WHERE m.rsid IN ({marks})", chunk):
            sites[chrom_key(chrom)][int(pos)][rs].update(
                ((ref or "").upper(), a.upper()) for a in (alt or "").split(","))
    return sites


def _joined_alts(calls: list[tuple[sqlite3.Row, tuple[str, str]]]) -> tuple[str, str] | None:
    """Undo the split of a record with two called ALTs. bcftools writes its 1/2 as 1/0 and
    0/1, one ALT per copy. Two 0/1 rows can be separate records and stay unresolved."""
    refs = {row["ref"].upper() for row, _ in calls}
    first, second = ({pair[i] for _, pair in calls} - refs for i in (0, 1))
    unused = {alt for row, pair in calls if refs.issuperset(pair)
              for alt in (row["alt"] or "").upper().split(",")}
    if not len(refs) == len(first) == len(second) == 1 or first == second \
            or unused & (first | second):
        return None
    return first.pop(), second.pop()


def _one_call(
    rows: Iterable[sqlite3.Row],
    records: set[_Allele],
    gt_alleles: _DecodeAlleles,
    low_confidence: _LowConfidence,
    one_copy: bool,
) -> CalledRow | None:
    """Keep the weakest compatible observation of the resolved pair."""
    def weakest(candidates: Iterable[sqlite3.Row]) -> CalledRow:
        row = min(candidates, key=lambda r: _quality_key(r, low_confidence))
        return cast(CalledRow, dict(row))

    calls = []
    for row in rows:
        ref: str = (row["ref"] or "").upper()
        alt: str = (row["alt"] or "").upper()
        compatible = any((ref, a) in records for a in alt.split(","))
        if not compatible:
            # An unrelated anchored indel can coexist with a SNP. Another SNP at
            # this position, even under a different rsID, may be the other ALT.
            if not (len(ref) == 1 and all(len(a) == 1 or a in PLACEHOLDER_ALTS
                                          for a in alt.split(",")) and
                    any(r == ref and len(a) == 1 for r, a in records)):
                continue
        gt: str | None = row["gt"]
        if not ref or "-" in (gt or ""):
            return None
        alleles = gt_alleles(gt, ref, alt)
        if alleles and len(alleles) == 1 and one_copy:
            alleles = [*alleles, *alleles]
        if not alleles or len(alleles) != 2 or any(
                not a or a in (".", "*") or a.startswith("<") for a in alleles):
            return None
        pair = alleles[0], alleles[1]
        if any(a != ref and (ref, a) not in records for a in pair):
            return None
        if not compatible:
            continue
        calls.append((row, pair))
    if len(calls) == 1:
        return cast(CalledRow, dict(calls[0][0]))
    result = resolved_pair((r["ref"], r["alt"], p) for r, p in calls)
    if result is not None:
        return weakest(r for r, p in calls if sorted(p) == sorted(result))
    alts = _joined_alts(calls)
    if alts is None:
        return None
    call = weakest(r for r, _ in calls)
    call["alt"], call["gt"] = ",".join(alts), "1/2"
    return call


def _quality_key(row: sqlite3.Row, low_confidence: _LowConfidence) -> _QualityKey:
    dp: int | None = row["dp"]
    gq: int | None = row["gq"]
    filt: object = row["filter"]
    return (not low_confidence(dp, gq, filt), filt in (None, "PASS"),
            gq is None, gq, dp is None, dp,
            row["chrom"], row["alt"] or "", row["rsid"] or "", str(filt), row["gt"])


def resolve_rows(
    sn: sqlite3.Connection,
    gn: sqlite3.Connection,
    rsids: Collection[str],
    gt_alleles: _DecodeAlleles,
    low_confidence: _LowConfidence,
    ambiguous: set[str] | None = None,
) -> dict[str, CalledRow]:
    """Batch indexed lookups by chromosome and position, retaining only one
    unambiguous placement per rsID. Never choose between loci by SQLite row order.
    """
    sites = _placements(sn, gn, rsids)
    resolved: dict[str, CalledRow] = {}
    blocked: set[str] = set()
    for chrom, positions in sites.items():
        names = variant_chrom_aliases(chrom)
        ph = ",".join("?" * len(names))
        for chunk, marks in _batches(positions, 900 - len(names)):
            rows: defaultdict[int, list[sqlite3.Row]] = defaultdict(list)
            for row in gn.execute("SELECT chrom,pos,ref,alt,gt,filter,dp,gq,rsid FROM variants "
                                  f"WHERE chrom IN ({ph}) AND pos IN ({marks})", [*names, *chunk]):
                rows[int(row["pos"])].append(row)
            for pos, variants in rows.items():
                for rs, records in positions[pos].items():
                    call = _one_call(variants, records, gt_alleles, low_confidence,
                                     single_copy(chrom, pos))
                    if call is None or rs in resolved or rs in blocked:
                        resolved.pop(rs, None)
                        blocked.add(rs)
                    else:
                        resolved[rs] = call
    if ambiguous is not None:
        ambiguous.update(blocked)
    return resolved
