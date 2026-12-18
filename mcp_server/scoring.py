"""Shared polygenic score arithmetic and its cache version."""

import bisect
import math
from collections.abc import Callable, Iterable, Mapping, Sequence
from typing import Literal, Protocol, overload

from .coverage import chrom_key
from .genotypes import COMPLEMENT as _COMP, PLACEHOLDER_ALTS, gt_alleles, resolved_pair

# Bump this when raw scores change. Genome coverage has a separate version.
# Version 4 reconciles mixed-case observations and withholds split genotypes
# selecting a symbolic placeholder. Rebuild panel distributions with --fill-eaf.
SCORING_VERSION = 4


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


class _CallRow(Protocol):
    @overload
    def __getitem__(self, key: Literal["ref"], /) -> str: ...
    @overload
    def __getitem__(self, key: Literal["alt", "gt"], /) -> str | None: ...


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
    tolerance = 8 * math.ulp(max(abs(raw), abs_sum))
    lower = bisect.bisect_left(lattice, raw - tolerance)
    upper = bisect.bisect_right(lattice, raw + tolerance)
    if upper == 0:
        return 0.0
    if lower == len(lattice):
        return 100.0
    rank = 50.0 * (lower + upper) / len(lattice)
    return max(0.1, min(99.9, round(rank, 1)))


def score_models(
    model_rows: Sequence[_ModelRow], by_pos: Mapping[tuple[str, int], Sequence[_CallRow]],
    wtype: str, callable_at: Callable[[str, int], bool] | None = None,
) -> tuple[float, int, int, bool, float, float]:
    """Sum the per-variant effect dosages for one score against the genome's calls in
    `by_pos` ({(chrom_key(chrom), pos): [variant rows]}). Returns
    (raw, used, mapped, palindromic, effect_eq_ref_frac, abs_sum). The precompute
    stores the sum of absolute contributions for percentile tie detection.

    `callable_at(norm_chrom, pos) -> bool` (optional)
    distinguishes genuine hom-ref from no-coverage at uncalled in-panel sites. Without
    it, every uncalled in-panel site is scored hom-ref (the only option for a coverage-
    less variant-only genome). With it, hom-ref is asserted ONLY where the genome was
    actually sequenced; no-coverage sites fall through to mean-imputation — matching how
    the panel mean-imputes a sample's missing genotype, so no-coverage sites don't pin
    effect==ref scores to the distribution extremes."""
    abs_sum = 0.0
    raw = 0.0
    used = 0
    palindromic = False
    n_panel = 0       # in-panel sites (ref_allele set) + how many have effect==ref. A high
    n_effeqref = 0    # fraction means the (coverage-blind) hom-ref assumption drives the
    for m in model_rows:  # score, so its percentile is fragile when there's no callable track
        w = m["weight"]
        if wtype in ("OR", "HR"):  # raw ratio -> log space; log(OR)/log(HR) weights
            # are already additive and fall through to be summed directly
            try:
                w = math.log(w)
            except (ValueError, TypeError):
                continue
        if m["ref_allele"]:
            n_panel += 1
            n_effeqref += (m["effect_allele"] or "").upper() == (m["ref_allele"]).upper()
        nc, pos = chrom_key(m["chrom"]), int(m["pos"])
        dosage: float | None = None
        recs = by_pos.get((nc, pos), [])
        if len(recs) > 1:
            dosage, pal = split_dosage(
                ((v["ref"], v["alt"], gt_alleles(v["gt"], v["ref"], v["alt"]))
                 for v in recs), m["effect_allele"], m["other_allele"])
            palindromic |= dosage is not None and pal
        elif recs:
            v = recs[0]
            al = gt_alleles(v["gt"], v["ref"], v["alt"])
            if al and len(al) == 2:
                dosage, pal = effect_dosage(al, m["effect_allele"], m["other_allele"],
                                            (v["ref"], v["alt"]))
                palindromic |= dosage is not None and pal
        if dosage is None and not recs and m["ref_allele"] and (
                callable_at is None or callable_at(nc, pos)):
            # Uncalled site that IS in the reference panel -> homozygous reference (a
            # variant-only store omits hom-ref sites; the panel carries 0|0 rows, so this
            # matches its observation model). Gated on `callable_at` so a no-coverage site
            # is treated as no-data (mean-imputed below), not silently asserted hom-ref.
            # Only when the genome has NO record here: a record we couldn't match (no-call,
            # haploid, an indel at a SNP site, an allele outside the model's set) means
            # the site is not an omitted hom-ref, so it is mean-imputed instead.
            d, pal = effect_dosage(
                (m["ref_allele"], m["ref_allele"]),
                m["effect_allele"], m["other_allele"])
            if d is not None:
                dosage, palindromic = d, palindromic or pal
        if dosage is not None:
            used += 1
        else:  # mean-impute, never silently 0 (coverage still reports it)
            dosage = 2.0 * (m["effect_allele_freq"] or 0.0)
        contribution = w * dosage
        raw += contribution
        abs_sum += abs(contribution)
    ref_frac = n_effeqref / n_panel if n_panel else 0.0
    return raw, used, len(model_rows), palindromic, ref_frac, abs_sum
