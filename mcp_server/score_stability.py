"""Range of a score with unread weights, and the selection rule built on it."""

import math
from collections.abc import Callable, Sequence
from fractions import Fraction
from itertools import product
from typing import Literal, NamedTuple

TAIL_PERCENT = 5.0
# Limit both the replay work and per-score storage. Larger models use the enclosure.
_REPLAY_ROWS = 256
# Check every completion of up to this many unread weights. The range of all
# completions grows with the number of weights, the error of their sum only with
# its root. For more weights use the likely range, or no large score would qualify.
FEW_TERMS = 5
SPREAD = 3.0  # standard deviations

type SelectionBlock = Literal[
    "rank_withheld", "homref_sensitive", "unmapped_weights", "unknown_bounds",
    "unstable_class", "stability_unproved", "unknown_caveat", "panel_tail_unproved", "ambiguous_population",
]


MAX_LATTICE = 1001


def lattice_indices(n: int) -> range | list[int]:
    if n <= MAX_LATTICE:
        return range(n)
    return [round(Fraction(i * (n - 1), MAX_LATTICE - 1)) for i in range(MAX_LATTICE)]


def tie_tolerance(scale: float) -> float:
    return 8 * math.ulp(scale)


def rank_class(rank: float) -> Literal["lower", "upper", "central"]:
    if rank <= TAIL_PERCENT:
        return "lower"
    if rank >= 100 - TAIL_PERCENT:
        return "upper"
    return "central"


class Likely(NamedTuple):
    """Where the sum lies when many weights are unread."""
    mean: float       # every unread dosage at its population mean
    sd: float         # of the unread part, for independent sites
    share: float      # that sd over the sd of the whole score
    largest: float    # weight of one unread copy. A rare allele hides in the sd


class Bounds(NamedTuple):
    low: float
    high: float
    min_scale: float
    max_scale: float
    exact: list[tuple[float, float]]
    likely: Likely | None = None

    def near(self, raw: float, lattice: Sequence[float]) -> "Bounds":
        """Narrow the range of all completions to the likely one, never below the raw sum.

        Neighboring sites are inherited together, so a real score varies more than
        independent sites would. The panel shows by how much. Its central 68 %
        span two standard deviations.
        """
        if self.likely is None or not lattice:
            return self
        mean, sd, share, largest = self.likely
        last = len(lattice) - 1
        panel_sd = (lattice[round(0.84 * last)] - lattice[round(0.16 * last)]) / 2
        reach = SPREAD * max(sd, share * panel_sd) + largest
        return self._replace(low=max(self.low, min(raw, mean - reach)),
                             high=min(self.high, max(raw, mean + reach)))


class Completions:
    """Add in the same order as the raw score, never subtract from a rounded sum.

    Each floating-point addition is monotone in both operands. Thus the two
    extremal choices at each addition bound every rounded sum, even under
    cancellation. The same argument applies separately to the absolute scale.
    """

    def __init__(self, size: int):
        self.low = self.high = self.min_scale = self.max_scale = 0.0
        self.terms: list[tuple[float, ...]] | None = [] if size <= _REPLAY_ROWS else None
        self.variable = 0
        self.mean = self.largest = 0.0
        # Variances and squared weights of all rows with a frequency, then of the unread ones.
        self.variance = self.squares = self.unread = self.unknown = 0.0

    def add(self, contribution: float, w: float, fixed: bool, freq: float | None) -> None:
        if freq is not None:
            variance = 2 * freq * (1 - freq) * w * w
            self.variance += variance
            self.squares += w * w
            self.unread += 0.0 if fixed else variance
        elif not fixed:
            self.unknown += w * w
        self.mean += contribution if fixed or freq is None else w * (2 * freq)
        if not fixed:
            self.largest = max(self.largest, abs(w))
        if fixed or w == 0:
            self.low += contribution
            self.high += contribution
            self.min_scale += abs(contribution)
            self.max_scale += abs(contribution)
            if self.terms is not None:
                self.terms.append((contribution,))
        else:
            self.low += min(0.0, 2*w)
            self.high += max(0.0, 2*w)
            self.max_scale += abs(2*w)
            self.variable += 1
            if self.terms is not None:
                self.terms.append((0.0, w, 2*w))

    def finish(self) -> Bounds | None:
        if not math.isfinite(self.max_scale):
            return None
        exact = []
        if (self.terms is not None and self.variable <= FEW_TERMS
                and math.ulp(self.min_scale) != math.ulp(self.max_scale)):
            for completion in product(*self.terms):
                raw = scale = 0.0
                for term in completion:
                    raw += term
                    scale += abs(term)
                exact.append((raw, scale))
        return Bounds(self.low, self.high, self.min_scale, self.max_scale, exact, self._likely())

    def _likely(self) -> Likely | None:
        if self.variable <= FEW_TERMS or not (0 < self.variance < math.inf):
            return None
        # A row without a frequency varies like the rest of the score, weight for weight.
        unread = self.unread + self.unknown * (self.variance / self.squares)
        likely = Likely(self.mean, math.sqrt(unread), math.sqrt(unread / self.variance), self.largest)
        return likely if all(map(math.isfinite, likely)) else None


def exclusion(
    rank: float | None, caveats: Sequence[str], known: Sequence[str],
    mapped: int, published: int | None, bounds: Bounds | None,
    window_rank: Callable[[float, float], float],
) -> SelectionBlock | None:
    """Require the raw class over the whole range on the very same panel."""
    if rank is None:
        return "rank_withheld"
    if "homref_sensitive" in caveats:
        return "homref_sensitive"
    if any(c not in known for c in caveats):
        return "unknown_caveat"
    if mapped != published:
        return "unmapped_weights"
    if bounds is None:
        return "unknown_bounds"

    target = rank_class(rank)

    def matches(value: float, scale: float) -> bool:
        t = tie_tolerance(scale)
        return rank_class(window_rank(value - t, value + t)) == target

    if bounds.exact:
        if all(matches(x, a) for x, a in bounds.exact):
            return None
        return "unstable_class"
    # abs_sum >= abs(raw) by induction. With constant ulp, rank is monotone,
    # so the two ends decide for the range. With changing ulp, widen by the largest
    # tolerance so BOTH ends of each possible tie window are enclosed, even
    # after rounding. Failure of that sufficient test does not prove a flip.
    scale = bounds.max_scale
    if math.ulp(bounds.min_scale) == math.ulp(scale):
        if matches(bounds.low, scale) and matches(bounds.high, scale):
            return None
        return "unstable_class"
    pad, smallest = tie_tolerance(scale), tie_tolerance(bounds.min_scale)
    low = window_rank(bounds.low - pad, bounds.low + smallest)
    high = window_rank(bounds.high - smallest, bounds.high + pad)
    if rank_class(low) == rank_class(high) == target:
        return None
    return "stability_unproved"
