"""Per-genome evidence and genotype resolution shared by traits and lineage."""

import sqlite3
from dataclasses import dataclass, field

from . import coverage, genotype_calls, trait_panel
from .genotypes import gt_alleles, resolved_pair
from .sqlite_checks import has_table
from .variant_stats import upload_count

REF_MISMATCH_LOGGED: set[str] = set()    # trait ids already logged for ref_mismatch (per process)
WGS_MIN_VARIANTS = 2_000_000   # "looks like a whole genome": total variant rows at least this
ASSUMED_REF_MIN_FREQ = 0.02    # below this (ref;ref) frequency a missing row is not read as reference
# multi-site models (traits-v2 spec)
INDEL_EVIDENCE_MIN = 10_000    # indel rows a genome must store before indel sites are read


def looks_like_wgs(conn: sqlite3.Connection) -> bool:
    """Require the uploader's row count and at least one row on every autosome."""
    total = upload_count(conn)
    if total is None or total < WGS_MIN_VARIANTS:
        return False
    return all(conn.execute("SELECT 1 FROM variants WHERE chrom IN (?, ?) LIMIT 1",
                            (str(c), f"chr{c}")).fetchone() is not None
               for c in range(1, 23))


def classify_site_row(row: sqlite3.Row, snp: dict) -> str:
    """-> 'ignore' | 'match' | 'ref_mismatch' | 'unexpected_allele'. Evaluation order is
    5a, 1, 4, 2, 3, 5 (spec "Genotype determination"); the first rule that applies wins."""
    ref = snp["ref"]
    R = (row["ref"] or "").upper()
    A = (row["alt"] or "").upper()
    if "," in A:                                          # 5a: unsplit multi-allelic ALT
        return "unexpected_allele"
    if (len(R) == 1 and R in "ACGT" and R != ref) or (len(R) > 1 and R[0] != ref):
        return "ref_mismatch"                             # 1: panel ref/strand is wrong
    if R == ref and ((len(A) == 1 and A in "ACGT") or A in genotype_calls.PLACEHOLDER_ALTS):
        return "match"                                    # 4: substitution or placeholder
    if R[:1] == ref:
        if A == "*":                                      # 2: spanning deletion
            return "unexpected_allele"
        if A and ((len(R) > 1 and A[0] != R[0])
                  or (len(R) == 1 and len(A) > 1 and A[0] != R[0])):
            return "unexpected_allele"                    # 2: MNV / complex row
        if A and A[0] == R[0] and (len(R) > 1 or len(A) > 1):
            return "ignore"                               # 3: anchored indel
    return "unexpected_allele"                            # 5: catch-all


def site_rows(gn: sqlite3.Connection, chrom: str, start: int, end: int) -> list[sqlite3.Row]:
    """Fetch possible observations across aliases, weakest evidence first.

    At equal depth and genotype quality prefer a failed filter, then break
    ties by the observation itself so the input order cannot affect grading.
    """
    names = coverage.variant_chrom_aliases(chrom)
    marks = ",".join("?" * len(names))
    return gn.execute(
        "SELECT rsid, chrom, pos, ref, alt, gt, filter, dp, gq "
        f"FROM variants WHERE chrom IN ({marks}) AND pos BETWEEN ? AND ? "
        "ORDER BY gq IS NULL, gq, dp IS NULL, dp, COALESCE(filter,'PASS') = 'PASS', "
        "filter, chrom, ref, alt, gt, rsid", (*names, start, end)).fetchall()


@dataclass
class GenotypeContext:
    ref_freq: dict[str, float] = field(default_factory=dict)   # rsid -> freq of the (ref;ref) genotype
    _wgs: bool | None = None
    _indel_ok: bool | None = None

    def looks_wgs(self, gn: sqlite3.Connection) -> bool:
        if self._wgs is None:
            self._wgs = looks_like_wgs(gn)
        return self._wgs

    def indel_evidence(self, gn: sqlite3.Connection) -> bool:
        """The genome stores at least INDEL_EVIDENCE_MIN small-indel rows (bounded count)."""
        if self._indel_ok is None:
            n = gn.execute("SELECT count(*) FROM (SELECT 1 FROM variants WHERE "
                           "length(ref) <> length(alt) AND alt <> '' AND "
                           "alt NOT GLOB '*[^ACGTacgt]*' LIMIT ?)",
                           (INDEL_EVIDENCE_MIN,)).fetchone()[0]
            self._indel_ok = n >= INDEL_EVIDENCE_MIN
        return self._indel_ok


@dataclass
class Genotype:
    cls: str | None = None        # hom_ref | het | hom_alt | None (undetermined)
    reason: str | None = None     # undetermined reason token
    call_row: sqlite3.Row | None = None       # the genome row behind a real call
    assumed: bool = False         # assumed reference, no supplied coverage track
    estimated: bool = False       # the assumption rests on depth estimated from the VCF
    confirmed: bool = False       # reference confirmed by callable_regions
    stored_chrom: str | None = None
    genotype: str | None = None   # "(A;G)"


def _class_of(pair: tuple[str, str], snp: dict) -> str:
    if pair == (snp["ref"], snp["ref"]):
        return "hom_ref"
    return "hom_alt" if pair == (snp["alt"], snp["alt"]) else "het"


def determine_genotype(gn: sqlite3.Connection, trait: dict, ctx: GenotypeContext) -> Genotype:
    snp = trait["snp"]
    rows = site_rows(gn, snp["chrom"], snp["pos"], snp["pos"])
    kinds = [classify_site_row(r, snp) for r in rows]
    if "ref_mismatch" in kinds:
        if trait["id"] not in REF_MISMATCH_LOGGED:
            REF_MISMATCH_LOGGED.add(trait["id"])
            trait_panel.panel_log.error("panel trait %s: genome REF disagrees with panel ref %s at "
                             "%s:%s; trait not determined", trait["id"], snp["ref"],
                             snp["chrom"], snp["pos"])
        return Genotype(reason="ref_mismatch")
    if "unexpected_allele" in kinds:
        return Genotype(reason="unexpected_allele")
    matching = [r for r, k in zip(rows, kinds, strict=True) if k == "match"]
    if matching:                                          # case 1
        res = reduce_matching_rows(matching, snp["ref"], snp["alt"])
        if isinstance(res, str):
            return Genotype(reason=res)
        row, pair = res
        return Genotype(cls=_class_of(pair, snp), call_row=row, stored_chrom=row["chrom"],
                        genotype=f"({pair[0]};{pair[1]})")
    return missing_row_geno(gn, snp, ctx)


def reduce_matching_rows(
    matching: list[sqlite3.Row], ref: str, alt: str,
) -> tuple[sqlite3.Row, tuple[str, str]] | str:
    """Matching rows of one site -> (row, sorted allele pair) | reason token."""
    allowed = {ref, alt}
    pairs = []
    for row in matching:
        called = gt_alleles(row["gt"], row["ref"], row["alt"])
        if called is None or len(called) != 2:
            return "no_call"
        first, second = sorted(x.upper() for x in called)
        pairs.append((row, (first, second)))
    if any(x not in allowed for _, p in pairs for x in p):
        return "unexpected_allele"
    result = resolved_pair((r["ref"], r["alt"], p) for r, p in pairs)
    if result is None:
        return "conflicting_rows"
    # Input is ordered weakest evidence first. Ignore unused split siblings.
    return next((r, p) for r, p in pairs if p == result)


def missing_row_geno(gn: sqlite3.Connection, snp: dict, ctx: GenotypeContext) -> Genotype:
    """A site with no usable row, read by the shared rule. A rare reference genotype is
    too implausible to assume. Shared by traits and models (an indel site has no ref_freq
    entry, so it has no plausibility guard)."""
    ref_gt = f"({snp['ref']};{snp['ref']})"
    c = snp["chrom"]
    absence, origin = coverage.absent_site(gn, c, snp["pos"], wgs=lambda: ctx.looks_wgs(gn),
                                           track=has_table(gn, "callable_regions"))
    if absence == "supplied_reference":                   # case 2: a supplied track decides
        r = gn.execute("SELECT chrom FROM callable_regions WHERE chrom IN (?, ?) AND "
                       "? BETWEEN start AND end AND status='callable' LIMIT 1",
                       (c, f"chr{c}", snp["pos"])).fetchone()
        return Genotype(cls="hom_ref", confirmed=True, genotype=ref_gt,
                        stored_chrom=r["chrom"] if r else c)
    if absence == "assumed_reference":                    # case 3
        f = ctx.ref_freq.get(snp["rsid"])
        if f is not None and f < ASSUMED_REF_MIN_FREQ:
            return Genotype(reason="implausible_reference")
        return Genotype(cls="hom_ref", assumed=True, estimated=origin == "estimated",
                        genotype=ref_gt)
    if absence == "deleted":
        return Genotype(reason="unexpected_allele")
    return Genotype(reason="not_wgs" if origin in ("no_track", "estimated") else "no_coverage")
