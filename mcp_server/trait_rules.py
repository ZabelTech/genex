"""Trait identity, evidence grades and score selection for PRS and discovery."""

from collections.abc import Callable, Iterable
from fractions import Fraction

from .schemas import RiskFactor

GRADE_ORDER = {"A": 0, "B": 1, "C": 2, "D": 3}   # ascending = best first; null -> 4
# Every caveat token `polygenic_scores.read_scores` can put on a `RiskFactor`, mapped to the grade
# cap its meaning justifies ("C" = at most C; None = no cap, B still reachable). A token
# our own code emits is known BY DEFINITION, so it belongs here with a decision; the
# fail-closed D in `grade_prs` is the net for a token that is NOT ours — from data, or
# from future code nobody has classified yet. Reaching that net with one of our own tokens
# was a registration bug: `_prs_basis` then printed "unrecognised caveat 'x'", which is
# false about a string this file writes.
# `tests/test_prs.py::PrsCaveatRegistrationTests` derives the emitted set from the AST of
# `polygenic_scores`, so adding a token without a decision here fails the suite.
PRS_CAVEAT_CAP = {
    # (1) The published EVIDENCE is weak (api-upgrades D4): B additionally requires an
    # evaluation in the person's superpopulation, so the absence of one caps at C.
    "no_published_evaluation": "C",
    "not_evaluated_in_population": "C",
    # (2) The score's INPUTS are unreliable — the evidence is fine, this genome's reading
    # of it is not. `low_coverage` has always capped at C; the two artifact flags say the
    # same kind of thing about an extreme percentile, so they cap the same way.
    "low_coverage": "C",
    "estimated_coverage": "C",
    "homref_sensitive": "C",
    "platform_sensitive": "C",
    # (3) Visible but not a defect: scored on the reported strand and flagged, never
    # silently mis-dosed. Decided B when the grade table was written.
    "palindromic": None,
    "unknown_filter": None,  # legacy direct calls without a recorded FILTER
    # (4) Withheld scores must lose to ranked alternatives for the same trait.
    "unsupported_rank": "D",
    "no_reference_distribution": "D",
    "reference_distribution_outdated": "D",
}
# The names only, derived — `PRS_CAVEAT_CAP` above is the single source of truth. Kept
# under this name because api-upgrades D4 and its spec/research/plan all refer to it.
PRS_KNOWN_CAVEATS = tuple(PRS_CAVEAT_CAP)


def direction(repute: str | None) -> str:
    r = (repute or "").strip().lower()
    return r if r in ("good", "bad") else "unknown"


def grade_prs(caveats: Iterable[str], ancestry_flag: str | None) -> str:
    """B..D (never A) for a PGS Catalog score: the worst cap over the caveats present in
    `PRS_CAVEAT_CAP`, with `ancestry_flag` capping at C (api-upgrades D4). A caveat that
    table does not classify is D, fail closed — that net is for a token from data or from
    unclassified future code, never for one `polygenic_scores.read_scores` emits (pinned by
    test_prs.PrsCaveatRegistrationTests)."""
    caps = [PRS_CAVEAT_CAP.get(c, "D") for c in caveats]
    if "D" in caps:
        return "D"
    if ancestry_flag or "C" in caps:
        return "C"
    return "B"


def trait_key(trait_efo: str | None, trait_reported: str | None, score_id: str) -> str:
    """Collapse key for scores of one trait: the full sorted EFO id set, else the
    lower-cased trait_reported, else the score itself (never merges distinct traits)."""
    ids = sorted({t.strip().upper() for t in (trait_efo or "").split(",") if t.strip()})
    if ids:
        return "efo:" + ",".join(ids)
    rep = (trait_reported or "").strip().lower()
    return "rep:" + rep if rep else "score:" + score_id


def prs_grade(f: RiskFactor) -> str:
    """The evidence grade of one RiskFactor (shared by discover and best_per_trait)."""
    return grade_prs(f.caveats, f.ancestry_flag) if f.selection_eligible else "D"


def collapse_best_per_trait(
    factors: Iterable[RiskFactor], grade_of: Callable[[RiskFactor], str],
) -> list[tuple[RiskFactor, int]]:
    """One score per trait key: -> [(kept, K)] in first-seen trait order, K = number of
    other members sharing the key. Winner = min over (grade, -coverage, score_id). The
    single implementation behind both `discover(lens='polygenic_extremes')` and
    `polygenic_scores(best_per_trait=True)`, so the two cannot disagree. `grade_of` maps a
    RiskFactor to its grade letter."""
    def winner_key(f: RiskFactor) -> tuple[int, Fraction, str]:
        # Eligibility guarantees a positive published count. Display coverage
        # can tie even when the underlying support fractions differ.
        assert f.variants_total is not None and f.variants_total > 0
        return GRADE_ORDER[grade_of(f)], Fraction(-f.variants_used, f.variants_total), f.score_id

    groups: dict[str, list[RiskFactor]] = {}
    for f in factors:
        if not f.selection_eligible:
            continue
        groups.setdefault(trait_key(f.trait_efo, f.trait_reported, f.score_id),
                          []).append(f)
    return [(min(members, key=winner_key), len(members) - 1)
            for members in groups.values()]
