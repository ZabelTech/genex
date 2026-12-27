"""Half-up rounding and rarity wording shared by findings and discovery."""

from __future__ import annotations

from decimal import Decimal, ROUND_HALF_UP


def decimal_value(x: float) -> Decimal:
    """Exact decimal of a float/int via its shortest repr — never Decimal(float)
    (Decimal(0.08) is 0.08000000000000000166..., so 1/x would round the wrong way)."""
    return Decimal(str(x))


def _round_half_up(d: Decimal, places: int = 0) -> Decimal:
    return d.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def _sig2(d: Decimal) -> Decimal:
    """`d` (> 0) rounded half-up to 2 significant figures."""
    return d.quantize(Decimal(1).scaleb(d.adjusted() - 1), rounding=ROUND_HALF_UP)


def rarity_phrase(freq: float, pop: str) -> str:
    """Plain-language rarity of a genotype with frequency `freq` (0 < freq <= 1) in
    superpopulation `pop`. freq < 0.1 -> 'about 1 in N people' (N = 1/freq, 2 s.f.,
    half-up, plain digits); else 'about P% of people'. Never called with freq <= 0."""
    if not freq or freq <= 0:
        raise ValueError("_rarity_phrase requires freq > 0")
    f = decimal_value(freq)
    if f < Decimal("0.1"):
        n = int(_sig2(Decimal(1) / f))
        return f"about 1 in {n} people of {pop} ancestry"
    return f"about {int(_round_half_up(f * 100))}% of people of {pop} ancestry"


def prs_rarity_phrase(percentile: float, pop: str) -> str:
    q = int(_round_half_up(decimal_value(percentile)))
    if q >= 50:
        return f"higher than about {q}% of {pop} reference individuals"
    return f"lower than about {100 - q}% of {pop} reference individuals"
