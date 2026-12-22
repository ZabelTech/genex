"""Variant lookup by rsID or coordinate, including coverage and follow-up hints."""

from __future__ import annotations

import asyncio
import sqlite3
from contextlib import closing

from . import availability, config, coordinates, coverage, genotype_calls, sqlite_checks, variant_identity
from .coverage import chrom_key, variant_chrom_aliases
from .errors import GenoscopeError, InsufficientEvidence, NotFound
from .schemas import FrequencyOut, VariantOut, VariantsOut
from .sqlite_checks import has_table


async def query_variant(rsid: str | None = None, chrom: str | None = None,
                        pos: int | None = None,
                        build: str = "GRCh37") -> VariantsOut:
    if rsid is not None and chrom is None and pos is None:
        rsid = coordinates.public_rsid(rsid)
    elif rsid is None and chrom and chrom.strip() and pos is not None:
        pos = coordinates.public_position(pos)
    else:
        raise GenoscopeError(
            "provide either rsid, or both chrom and pos",
            suggestion="Use only one form: rsid='rs53576', or chrom='3' and pos=8762685")
    try:
        return await asyncio.to_thread(_query_variant, rsid, chrom, pos, build)
    except sqlite3.OperationalError as exc:
        # Validation and the first SELECT can straddle a writer taking a lock.
        code = getattr(exc, "sqlite_errorcode", 0) & 0xFF
        if code not in (sqlite3.SQLITE_BUSY, sqlite3.SQLITE_LOCKED):
            raise
        raise GenoscopeError("Variant lookup busy", entity="variant",
                             suggestion="Retry after the current write completes.") from exc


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
    cols = "chrom,pos,rsid,submitted_id,rsid_status,ref,alt,gt,gq,dp,qual,filter"

    def at_position(conn: sqlite3.Connection, ch: str | None, p: int) -> list[sqlite3.Row]:
        names = variant_chrom_aliases(ch)
        marks = ",".join("?" for _ in names)
        return conn.execute(f"SELECT {cols} FROM variants WHERE chrom IN ({marks}) AND pos=?",
                            (*names, int(p))).fetchall()

    cover = over = None
    with closing(config.connect_ro("genome")) as c:
        bundle = variant_identity.catalog_bundle(c)
        ent: str | None
        if rsid:
            ent = coordinates.norm_rsid(rsid)
            matched = variant_identity.matched_ids(c)
            rows = c.execute(f"SELECT {cols} FROM variants WHERE rowid IN "
                             f"(SELECT variant_id FROM ({matched}) WHERE rsid=?)", (ent,)).fetchall()
            sites = []
            if not rows:
                # The genome may use a different rsID for the same allele.
                by_loc: dict[tuple[str, int], list[tuple[str, str | None]]] = {}
                for ch, p, ref, alt in _snpedia_loci(ent):
                    by_loc.setdefault((chrom_key(ch), int(p)), []).append((ref, alt))
                for (ch, p), recs in sorted(by_loc.items()):
                    cand = at_position(c, ch, p)
                    rows.extend(v for v in cand
                                if _allele_compatible(v["ref"], v["alt"], recs))
                    if not cand:
                        sites.append((ch, p))
                # Raw matches are reportable across locations. Without one, even
                # sites occupied by an incompatible allele count toward ambiguity.
                if not rows and len(by_loc) > 1:
                    raise InsufficientEvidence(
                        f"{ent} has multiple GRCh37 placements and no matching variant",
                        entity="variant",
                        suggestion="Specify the GRCh37 coordinate with query_variant(chrom=..., pos=...)")
        else:
            assert pos is not None  # validated by query_variant
            ent = f"{chrom}:{pos}"
            sites = [(str(chrom), int(pos))]
            rows = at_position(c, chrom, pos)
        if not rows:  # no ALT call here — is the site callable (hom-ref) or unread?
            over = coverage.deletion_over(c, *sites[0]) if sites else None
            cover = ("deleted", None) if over else coverage.callable_status(c, sites)
        else:
            freq = genotype_calls.row_frequencies(c, rows)
    if not rows:
        if cover:
            return VariantsOut(total_matches=0, variants=[], status=cover[0],
                               region_mean_dp=cover[1], query_build=b,
                               lifted_from=lifted_from,
                               next=[f"query_variant(chrom={over[0]!r}, pos={over[1]})"]
                               if over else [])
        raise NotFound(f"variant {ent} not found in this genome", entity="variant",
                       suggestion="check the rsID / position (genome build is GRCh37)")
    rows.sort(key=lambda r: r["filter"] != "PASS")  # PASS first; stable otherwise
    variants = []
    for row in rows:
        key = (row["chrom"], row["pos"], row["ref"], row["alt"])
        fields = sqlite_checks.row_dict(row)
        if bundle:
            fields["rsid_source"] = variant_identity.SOURCE
            fields["rsid_bundle"] = bundle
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
