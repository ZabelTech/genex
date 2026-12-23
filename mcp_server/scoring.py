"""Shared polygenic score arithmetic and its cache version."""

import bisect
import math
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from typing import Literal, NamedTuple, Protocol, overload

from .score_stability import Bounds, Completions, tie_tolerance
from .coverage import CoverageLookup, CoverageStatus, chrom_key
from .genotypes import COMPLEMENT as _COMP, PLACEHOLDER_ALTS, gt_alleles, resolved_pair

# Bump this when raw scores change. Genome coverage has a separate version.
# Version 4 reconciles mixed-case observations and withholds split genotypes
# selecting a symbolic placeholder. Rebuild panel distributions with --fill-eaf.
# Version 5 couples the distribution and cache to the panel uncertainty policy.
# Version 4 readers must withhold ranks produced under this publication format.
# Version 6 leaves out rows that the panel cannot score on both sides and replaces
# the range of all completions by the likely one where many weights are unread.
SCORING_VERSION = 6


# Rows can be named database rows or dictionaries.
class _ModelRow(Protocol):
    @overload
    def __getitem__(self, key: Literal["chrom"], /) -> str: ...
    @overload
    def __getitem__(self, key: Literal["pos"], /) -> int: ...
    @overload
    def __getitem__(self, key: Literal["weight"], /) -> float: ...
    @overload
    def __getitem__(self, key: Literal["effect_allele_freq"], /) -> float | None: ...
    @overload
    def __getitem__(self, key: Literal["effect_allele", "other_allele", "ref_allele"],
                    /) -> str | None: ...


class GenomeCall(NamedTuple):
    """A retained genotype from the uploader or a compatible direct database."""
    ref: str
    alt: str | None
    gt: str | None
    unknown_filter: bool = False


def effect_dosage(
    alleles: Iterable[str], effect: str | None, other: str | None,
    site: tuple[str, str | None] | None = None,
) -> tuple[int | None, bool]:
    """Return (copies of the effect allele, palindromic). An incompatible call
    yields None for the dosage so the caller can impute the mean.

    `other` can name one or more alleles ('C/A' or 'C,A'). Ignore any repeat
    of `effect`. Try the reported strand first and then the complement, requiring
    all called alleles to match on the same strand. If `other` contains the
    complement of `effect`, flag the site as palindromic and use only the
    reported strand.

    When `other` is missing, require all called alleles to have the same length
    as `effect`. Count direct matches. If only the complement matches, the
    dosage is ambiguous. If neither matches, return zero.

    When supplied, `site` gives the VCF (ref, alt). Match indel models only to
    indel records so an anchor base cannot be mistaken for an SNV. With no
    `other`, an effect longer than one base implies an indel model.
    """
    e = (effect or "").upper()
    others = {x for x in (other or "").upper().replace(",", "/").split("/") if x} - {e}
    ua = [x.upper() for x in alleles]
    palindromic = _COMP.get(e) in others
    if any(not a or a in (".", "*") or a.startswith("<") for a in ua):
        return None, palindromic
    if site is not None:
        model_indel = (len({len(x) for x in others | {e}}) > 1 if others
                       else len(e) > 1)
        rec = [site[0]] + (site[1].split(",") if site[1] else [])
        if model_indel != (len({len(x) for x in rec}) > 1):
            return None, palindromic
    if not others:
        if any(len(x) != len(e) for x in ua):
            return None, False
        if e in ua:
            return ua.count(e), False
        if _COMP.get(e) in ua:
            return None, False                      # maybe `effect` on the other strand
        return 0, False
    if all(x == e or x in others for x in ua):
        return ua.count(e), palindromic
    ce, cos = _COMP.get(e), {_COMP.get(o) for o in others}
    if ce and None not in cos and not palindromic and all(
            x == ce or x in cos for x in ua):
        return ua.count(ce), palindromic            # opposite strand
    return None, palindromic


def split_dosage(
    records: Iterable[tuple[str, str | None, Sequence[str] | None]],
    effect: str | None, other: str | None,
) -> tuple[int | None, bool]:
    """Resolve split siblings once per site for both the panel and genome.

    Decomposition may emit an unused 0/0 ALT alongside the observed ALT.
    Ignore unrelated record kinds, then require one unambiguous diploid
    observation. A competing call or a no-call is unresolved, so impute.
    """
    ea = (effect or "").upper()
    others = {a for a in (other or "").upper().replace(",", "/").split("/") if a} - {ea}
    indel = any(len(a) != len(ea) for a in others) if others else len(ea) > 1
    matching, mixed = [], []
    for ref, alt, alleles in records:
        alts = (alt or "").split(",")
        if any(len(a) != len(ref) for a in alts) != indel:
            # A selected gVCF placeholder is unknown evidence at this site.
            # Its string length must not make it an unrelated indel.
            if any(a.upper() in PLACEHOLDER_ALTS for a in (alleles or alts)):
                return None, False
            # A mixed SNP/indel row cannot supply an SNV call on its own,
            # but a 0/0 for G,AT still contradicts a called G.
            if not indel and any(len(a) == len(ref) for a in alts):
                mixed.append((ref, alt, alleles))
            continue
        matching.append((ref, alt, alleles))
    pair = resolved_pair(matching)
    if pair is None or (mixed and resolved_pair(matching + mixed) != pair):
        return None, False
    return effect_dosage(pair, effect, other)


def prs_percentile(raw: float, lattice: Sequence[float], abs_sum: float) -> float | None:
    """Midrank on the sorted reference lattice. Count half the ties as below.

    Discovery reads 0 and 100 as *strictly* outside the reference range. Reserve
    these endpoints even when rounding a rank on a large panel to one decimal.
    """
    if not lattice:
        return None
    # Region workers and the genome can add identical weights in different
    # orders. With cancellation, the sum of absolute contributions sets the
    # roundoff scale, not the tiny residual. Never use a fixed absolute floor.
    tolerance = tie_tolerance(max(abs(raw), abs_sum))
    return window_rank(lattice, raw - tolerance, raw + tolerance)


def window_rank(lattice: Sequence[float], low: float, high: float) -> float:
    """Rank a tie window on a verified nonempty lattice."""
    lower = bisect.bisect_left(lattice, low)
    upper = bisect.bisect_right(lattice, high)
    if upper == 0:
        return 0.0
    if lower == len(lattice):
        return 100.0
    rank = 50.0 * (lower + upper) / len(lattice)
    return max(0.1, min(99.9, round(rank, 1)))


_Detail = Literal["estimated", "filtered", "no_coverage", "unresolved_split", "unknown_filter"]


class SiteEvidence(NamedTuple):
    """One dosage and its source. A detail describes a subset of a source."""
    source: Literal["observed", "supplied_reference", "assumed", "imputed", "unusable"]
    dosage: float
    palindromic: bool = False
    detail: _Detail | None = None


class EvidenceCounts(NamedTuple):
    observed: int = 0
    supplied_reference: int = 0
    assumed: int = 0
    imputed: int = 0
    unusable: int = 0
    # Subcounts. Estimated depth can inform an assumption. Exclusions and
    # unresolved records either take the frequency fallback or contribute zero.
    estimated: int = 0
    filtered: int = 0
    no_coverage: int = 0
    unresolved_split: int = 0
    unknown_filter: int = 0   # observed sites with missing FILTER metadata

    @property
    def used(self) -> int:
        return self.observed + self.supplied_reference


class GenomeScore(NamedTuple):
    raw: float
    counts: EvidenceCounts
    mapped: int
    palindromic: bool
    ref_frac: float
    abs_sum: float
    bounds: Bounds | None


def _fallback(m: _ModelRow, detail: _Detail | None = None) -> SiteEvidence:
    # Preserve the panel arithmetic when neither catalog nor panel has a
    # frequency. Distinguish that placeholder zero from a known zero frequency.
    freq = m["effect_allele_freq"]
    if freq is None:
        return SiteEvidence("unusable", 0.0, detail=detail)
    return SiteEvidence("imputed", 2.0 * freq, detail=detail)


def site_evidence(
    m: _ModelRow, recs: Sequence[GenomeCall], status: CoverageStatus | None,
) -> SiteEvidence:
    """Resolve retained calls first. Coverage cannot rescue an unresolved observation."""
    effect, other = m["effect_allele"], m["other_allele"]
    if len(recs) > 1:
        dosage, pal = split_dosage(
            ((v.ref, v.alt, gt_alleles(v.gt, v.ref, v.alt))
             for v in recs), effect, other)
        if dosage is None:
            return _fallback(m, "unresolved_split")
        unknown = any(v.unknown_filter for v in recs)
        return SiteEvidence("observed", dosage, pal, "unknown_filter" if unknown else None)
    if recs:
        v = recs[0]
        al = gt_alleles(v.gt, v.ref, v.alt)
        if al and len(al) == 2:
            dosage, pal = effect_dosage(al, effect, other, (v.ref, v.alt))
            if dosage is not None:
                return SiteEvidence("observed", dosage, pal,
                                    "unknown_filter" if v.unknown_filter else None)
        return _fallback(m)
    return _uncalled(m, status)


def _uncalled(m: _ModelRow, status: CoverageStatus | None) -> SiteEvidence:
    if status == "deleted":
        return _fallback(m)
    if status == "filtered":
        return _fallback(m, "filtered")
    if status == "no_coverage":
        return _fallback(m, "no_coverage")
    detail: _Detail | None = "estimated" if status == "estimated_coverage" else None
    ref = m["ref_allele"]
    if ref:
        dosage, pal = effect_dosage((ref, ref), m["effect_allele"], m["other_allele"])
        if dosage is not None:
            if status == "homozygous_reference":
                return SiteEvidence("supplied_reference", dosage, pal)
            return SiteEvidence("assumed", dosage, pal, detail)
    return _fallback(m, detail)


def score_evidence(
    model_rows: Sequence[_ModelRow], by_pos: Mapping[tuple[str, int], Sequence[GenomeCall] | None],
    wtype: str, coverage_at: CoverageLookup | None = None, compared: bool = False,
) -> GenomeScore:
    """Sum in model order. A None entry marks a site with only filtered rows.

    A missing key is a genuinely absent site. Only those sites may take
    supplied or assumed reference dosages from the panel.

    `compared`: this model was scored on a panel. A row still without a frequency
    adds zero to every panel member, because the panel has no genotype for it.
    The person's own copies would shift only the person, so they add zero too.
    """
    raw = abs_sum = 0.0
    tally: Counter[str] = Counter()
    palindromic = False
    n_panel = n_effeqref = 0
    completions = Completions(len(model_rows))
    known = wtype in ("beta", "OR", "HR", "log(OR)", "ln(OR)", "log(HR)")
    ratio = wtype in ("OR", "HR")
    # A model repeats a few pairs of call and alleles millions of times.
    observed: dict[tuple[GenomeCall, str | None, str | None], SiteEvidence] = {}
    for m in model_rows:
        w = m["weight"]
        if type(w) not in (int, float) or not math.isfinite(w) or (ratio and w <= 0):
            known = False
            tally["unusable"] += 1
            continue
        if ratio:
            w = math.log(w)
        if m["ref_allele"]:
            n_panel += 1
            n_effeqref += (m["effect_allele"] or "").upper() == m["ref_allele"].upper()
        nc, pos = chrom_key(m["chrom"]), int(m["pos"])
        recs = by_pos.get((nc, pos), ())
        if recs and len(recs) == 1:
            pair = recs[0], m["effect_allele"], m["other_allele"]
            site = observed.get(pair) or site_evidence(m, recs, None)
            if site.source == "observed":  # any other source depends on the row's frequency
                observed[pair] = site
        elif recs is None:
            site = _fallback(m, "filtered")
        else:
            status = coverage_at(nc, pos) if not recs and coverage_at is not None else None
            site = site_evidence(m, recs, status)
        freq = m["effect_allele_freq"]
        if compared and freq is None:
            completions.add(0.0, -w, False, None)  # members' copies are unread as well
            if site.source != "unusable":
                site = SiteEvidence("unusable", 0.0)
        tally[site.source] += 1
        if site.detail:
            tally[site.detail] += 1
        palindromic |= site.palindromic
        contribution = w * site.dosage
        completions.add(contribution, w, site.source in ("observed", "supplied_reference"), freq)
        raw += contribution
        abs_sum += abs(contribution)
    ref_frac = n_effeqref / n_panel if n_panel else 0.0
    return GenomeScore(raw, EvidenceCounts(**tally), len(model_rows), palindromic, ref_frac,
                       abs_sum, completions.finish() if known else None)


MIN_SUPPORTED_PERCENT = 90
RankBlock = Literal[
    "invalid_denominator", "inconsistent_counts", "no_support", "insufficient_support",
    "estimated_coverage", "filtered", "no_coverage", "unresolved_split",
]


class RankEligibility(NamedTuple):
    coverage: float | None
    reason: RankBlock | None

    def passes_filter(self, minimum: float) -> bool:
        """Allow raw inspection by default, even with an invalid denominator."""
        return (self.coverage or 0.0) >= minimum

    def percentile(self, raw: float, lattice: Sequence[float], abs_sum: float) -> float | None:
        return prs_percentile(raw, lattice, abs_sum) if self.reason is None else None


def consistent_counts(counts: EvidenceCounts, mapped: int) -> bool:
    """Validate the partition separately from the published catalog denominator."""
    if any(type(n) is not int or n < 0 for n in (mapped, *counts)):
        return False
    fallback = counts.imputed + counts.unusable
    excluded = counts.filtered + counts.no_coverage + counts.unresolved_split
    return (counts.used + counts.assumed + fallback == mapped
            and counts.unknown_filter <= counts.observed
            and excluded <= fallback
            and counts.estimated + excluded <= counts.assumed + fallback)


def rank_eligibility(
    counts: EvidenceCounts, mapped: int, published: int | None,
) -> RankEligibility:
    """Use the full published model, before display rounding or caller filters."""
    if type(published) is not int or published <= 0:
        return RankEligibility(None, "invalid_denominator")
    if not consistent_counts(counts, mapped) or mapped > published:
        return RankEligibility(None, "inconsistent_counts")
    if not counts.used:
        # Name a cause only if it accounts for every mapped site.
        if mapped and counts.estimated == mapped:
            return RankEligibility(0.0, "estimated_coverage")
        if mapped and counts.filtered == mapped:
            return RankEligibility(0.0, "filtered")
        if mapped and counts.no_coverage == mapped:
            return RankEligibility(0.0, "no_coverage")
        if mapped and counts.unresolved_split == mapped:
            return RankEligibility(0.0, "unresolved_split")
        return RankEligibility(0.0, "no_support")
    fraction = counts.used / published
    if 100 * counts.used < MIN_SUPPORTED_PERCENT * published:
        return RankEligibility(fraction, "insufficient_support")
    return RankEligibility(fraction, None)
