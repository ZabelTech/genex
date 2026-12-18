"""Variant lookup by rsID or coordinate, including coverage and follow-up hints."""

from __future__ import annotations

import asyncio
import sqlite3
from contextlib import closing

from . import availability, config, coordinates, coverage, genotype_calls, sqlite_checks
from .coverage import chrom_aliases, chrom_key
from .errors import GenoscopeError, NotFound
from .schemas import FrequencyOut, VariantOut, VariantsOut
from .sqlite_checks import has_table


async def query_variant(rsid: str | None = None, chrom: str | None = None,
                        pos: int | None = None,
                        build: str = "GRCh37") -> VariantsOut:
    if rsid is not None:
        rsid = coordinates.public_rsid(rsid)
    if not rsid and not (chrom and pos is not None):
        raise GenoscopeError(
            "provide either rsid, or both chrom and pos",
            suggestion="e.g. rsid='rs53576', or chrom='3' and pos=8762685")
    return await asyncio.to_thread(_query_variant, rsid, chrom, pos, build)


def _snpedia_loci(rsid: str | None) -> list[tuple[str, int, str, str | None]]:
    """All GRCh37 (chrom,pos,ref,alt) dbSNP records for an rsID from snpedia_loci,
    or [] if the table/rsID is absent. Lets query_variant recover when the genome's
    stored rsID differs from the queried one (co-located dbSNP records / merges) —
    they share the position; ref/alt let the fallback drop allele-incompatible
    co-located variants."""
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            if not has_table(sn, "snpedia_loci"):
                return []
            return [(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in sn.execute(
                "SELECT chrom,pos,ref,alt FROM snpedia_loci WHERE rsid=?", (rsid,))]
    except GenoscopeError:
        return []


def _allele_compatible(
    g_ref: str, g_alt: str | None, records: list[tuple[str, str | None]],
) -> bool:
    """True iff the genome row (g_ref,g_alt) matches any (ref,alt) in `records`:
    same REF and an overlapping ALT allele. dbSNP and genome alleles are both
    plus-strand reference coordinates, so this is a direct compare (no
    StabilizedOrientation). Drops co-located variants with different alleles (e.g.
    an INDEL sharing the site). The genome VCF is decomposed (one ALT/row), so the
    comma-split only matters for multiallelic dbSNP ALT like 'C,A'."""
    g_alts = set((g_alt or "").split(","))
    return any(ref == g_ref and g_alts & set((alt or "").split(","))
               for ref, alt in records)


def _query_variant(
    rsid: str | None, chrom: str | None, pos: int | None, build: str = "GRCh37",
) -> VariantsOut:
    b = coordinates.normalize_build(build)
    lifted_from = None
    if chrom is not None and pos is not None and b == "GRCh38":
        lifted_from = f"GRCh38 {chrom}:{pos}"  # record the input before we overwrite it
        chrom, pos = coordinates.lift_to_grch37(chrom, pos)
    cols = "chrom,pos,rsid,ref,alt,gt,gq,dp,qual,filter"

    def at_position(conn: sqlite3.Connection, ch: str | None, p: int) -> list[sqlite3.Row]:
        names = chrom_aliases(ch)
        marks = ",".join("?" for _ in names)
        return conn.execute(f"SELECT {cols} FROM variants WHERE chrom IN ({marks}) AND pos=?",
                            (*names, int(p))).fetchall()

    cover = None
    with closing(config.connect_ro("genome")) as c:
        ent: str | None
        if rsid:
            ent = coordinates.norm_rsid(rsid)
            rows = c.execute(f"SELECT {cols} FROM variants WHERE rsid=?",
                             (ent,)).fetchall()
            sites = []
            if not rows:  # rsID miss: recover via the rsID's GRCh37 locus (the
                by_loc: dict[tuple[str, int], list[tuple[str, str | None]]] = {}  # genome may key a co-located rsID here). Group dbSNP
                for ch, p, ref, alt in _snpedia_loci(ent):  # records by position,
                    by_loc.setdefault((chrom_key(ch), int(p)), []).append((ref, alt))
                rows = []  # then keep only genome rows whose alleles match this
                for (ch, p), recs in by_loc.items():  # rsID — drops co-located
                    cand = at_position(c, ch, p)
                    rows += [v for v in cand
                             if _allele_compatible(v["ref"], v["alt"], recs)]
                    # A different ALT at this position rules out inferring a
                    # reference genotype from coverage alone.
                    if not cand:
                        sites.append((ch, p))
        else:
            assert pos is not None  # validated by query_variant
            ent = f"{chrom}:{pos}"
            sites = [(str(chrom), int(pos))]
            rows = at_position(c, chrom, pos)
        if not rows:  # no ALT call here — is the site callable (hom-ref) or unread?
            cover = coverage.callable_status(c, sites)
        else:
            freq = genotype_calls.row_frequencies(c, rows)
    if not rows:
        if cover:
            return VariantsOut(total_matches=0, variants=[], status=cover[0],
                               region_mean_dp=cover[1], query_build=b,
                               lifted_from=lifted_from)
        raise NotFound(f"variant {ent} not found in this genome", entity="variant",
                       suggestion="check the rsID / position (genome build is GRCh37)")
    rows.sort(key=lambda r: r["filter"] != "PASS")  # PASS first; stable otherwise
    variants = []
    for row in rows:
        key = (row["chrom"], row["pos"], row["ref"], row["alt"])
        fields = sqlite_checks.row_dict(row)
        fields["frequency"] = FrequencyOut.model_validate(freq[key])
        variants.append(VariantOut.model_validate(fields))
    return VariantsOut(total_matches=len(rows), variants=variants,
                       query_build=b, lifted_from=lifted_from,
                       next=_variant_next(ent if rsid else rows[0]["rsid"]))


def _variant_next(rsid: str | None) -> list[str]:
    rsid = coordinates.exact_rsid(rsid)
    if rsid and availability.has_genotype_attrs(rsid):
        return [f"query_findings(rsid={rsid!r})"]
    return []
