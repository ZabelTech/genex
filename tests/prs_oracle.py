"""Small synthetic PRS reference. No imports from the builders or server.

A float input denotes the exact value stored in a REAL column. String inputs
instead exercise literal-decimal semantics. Transform bare ratios once to
binary64. Keep products and sums rational until the raw/scale storage boundary.
"""
from fractions import Fraction
from itertools import product
import math
import json
from typing import NamedTuple


class Score(NamedTuple):
    raw: Fraction
    scale: Fraction


def score(weights, doses, kind="beta"):
    if kind not in {"OR", "HR", "beta", "ln(OR)", "log(OR)", "log(HR)"}:
        raise ValueError(kind)
    raw = scale = Fraction()
    for weight, dose in zip(weights, doses, strict=True):
        if kind in {"OR", "HR"}:
            weight = math.log(float(weight))
        term = Fraction(weight) * Fraction(dose)
        raw += term
        scale += abs(term)
    return Score(raw, scale)


def lattice(values, limit=1001):
    """Equally spaced indices, including both endpoints. Round half to even."""
    ordered = sorted(map(float, values))
    if len(ordered) <= limit:
        return ordered
    return [ordered[round(Fraction(i * (len(ordered) - 1), limit - 1))]
            for i in range(limit)]


def observed_panel(values):
    """Encode a synthetic v5 distribution whose full panel was observed."""
    full = sorted(values)
    sampled = lattice(full)
    if len(full) == len(sampled):
        return json.dumps({"lattice": full, "complete": True})
    return json.dumps({"lattice": sampled, "lower": full, "upper": full})


def percentile(query, panel):
    if not panel:
        return None
    raw = Fraction(float(query.raw))
    tolerance = 8 * Fraction(math.ulp(float(query.scale)))
    below = tied = 0
    for value in panel:
        distance = Fraction(float(value)) - raw
        if abs(distance) <= tolerance:
            tied += 1
        elif distance < 0:
            below += 1
    n = len(panel)
    if below == n:
        return 100.0
    if not (below or tied):
        return 0.0
    tenths = round(Fraction(500 * (2 * below + tied), n))
    return max(1, min(999, tenths)) / 10


def completions(weights, doses):
    for copies in product(*(range(3) if d is None else [d] for d in doses)):
        yield score(weights, copies)


def panel_ranks(query, groups):
    """Independent sample uncertainty. Each group is (count, possible scores).

    The query window is fixed. Each reference member's contribution to its
    midrank is nonincreasing in that member's score. Enumerating all dosages
    within a member then repeating its extrema realizes both panel bounds.
    """
    minimum, maximum = [], []
    for count, options in groups:
        values = [s.raw for s in options]
        minimum.extend([min(values)] * count)
        maximum.extend([max(values)] * count)
    return percentile(query, maximum), percentile(query, minimum)


def reference_grade(rank):
    """Only for the supplied-coverage, all-REF, no-other-caveats fixture."""
    return "C" if rank <= 1 or rank >= 99 else "B"


def leaders(ranks, floor):
    """All scores have equal supported coverage in this two-score fixture."""
    grades = {sid: reference_grade(r) for sid, r in ranks.items()}
    best = min(grades.values())
    return sorted(sid for sid, grade in grades.items() if grade == best and grade <= floor)
