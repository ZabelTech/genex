"""Ordering rules for discovery lenses and decks."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

from . import trait_rules
from .schemas import CallQuality, Evidence, Finding, GwasStatement, Insight, Rarity, RiskFactor

_GRADE_NULL = 4
_ACTIONABILITY_ORDER = ("prescribing", "lifestyle")


@dataclass
class GenotypeCandidate:
    """One genotype/genoset candidate on its way from grading to the envelope."""
    kind: str                       # "genotype" | "genoset"
    id: str
    title: str
    evidence: Evidence | None
    magnitude: float | None
    repute: str | None
    gene: str | None = None
    genotype: str | None = None
    finding: Finding | None = None
    rarity: Rarity | None = None
    caveats: list[str] = field(default_factory=list)
    call: CallQuality | None = None
    clump_size: int = 1
    # The SNPedia blurb (genotype) or the genoset summary: `_sensitivity` reads it, and it
    # is not recoverable from the finished Insight (there it is folded into `title`).
    summary: str | None = None
    associations: list[GwasStatement] = field(default_factory=list)


def genotype_key(
    lens: str, candidate: GenotypeCandidate,
) -> tuple:
    """Sort low-confidence calls last, then apply the lens priorities and ID tiebreaker."""
    assert candidate.evidence is not None
    grade = candidate.evidence.grade
    grade_order = trait_rules.GRADE_ORDER[grade] if grade else _GRADE_NULL
    low_confidence = bool(candidate.call and candidate.call.low_confidence)
    magnitude = -(candidate.magnitude or 0.0)
    identity = (candidate.id, candidate.genotype or "", candidate.summary or "",
                candidate.repute or "", candidate.gene or "")
    if lens == "surprising":
        assert candidate.rarity is not None and candidate.rarity.genotype_freq is not None
        return (low_confidence, candidate.rarity.genotype_freq, grade_order, magnitude, identity)
    if lens == "good_news":
        return (low_confidence, grade_order, magnitude, identity)
    return (low_confidence, magnitude, grade_order, identity)


def rank_genotypes(lens: str, candidates: Sequence[GenotypeCandidate]) -> list[GenotypeCandidate]:
    """Select each LD clump's highest-ranked lead and rank it with ungrouped candidates."""
    groups: dict[int, list[GenotypeCandidate]] = {}
    leads, genosets = [], []
    for candidate in candidates:
        if candidate.kind == "genoset":
            genosets.append(candidate)
            continue
        assert candidate.finding is not None
        clump_id = candidate.finding.clump_id
        if clump_id is None:
            leads.append(candidate)
        else:
            groups.setdefault(clump_id, []).append(candidate)
    for members in groups.values():
        lead = min(members, key=lambda c: genotype_key(lens, c))
        lead.clump_size = len(members)
        leads.append(lead)
    return sorted(leads + genosets, key=lambda c: genotype_key(lens, c))


def prs_key(factor: RiskFactor, grade: str) -> tuple[float, int, str]:
    """Order eligible PRS tails by distance from the median, then grade and score ID."""
    assert factor.percentile is not None
    return (-abs(factor.percentile - 50), trait_rules.GRADE_ORDER[grade], factor.score_id)


def pgx_key(insight: Insight) -> tuple[int, str]:
    """Order eligible pharmacogenes by grade, then gene symbol."""
    grade = insight.evidence.grade
    assert grade is not None
    return (trait_rules.GRADE_ORDER[grade], insight.id)


def fun_key(
    undetermined: bool, low_confidence: bool, outside_population: bool,
    grade: str, file_index: int,
) -> tuple[bool, bool, bool, int, int]:
    """Apply the same panel order to curated SNPs and models."""
    return (undetermined, low_confidence, outside_population,
            trait_rules.GRADE_ORDER[grade], file_index)


def round_robin(lists: Sequence[Sequence[Insight]]) -> list[Insight]:
    """One item per source per round, in the fixed source order, each source keeping its
    own order; no scores are compared across sources. When a source's next item has an id
    already taken (the same rsID can be both `surprising` and `good_news`), it advances to
    its following item WITHIN THE SAME ROUND, so a duplicate costs the deck no slot."""
    pos = [0] * len(lists)
    taken: set[str] = set()
    out: list[Insight] = []
    while True:
        progressed = False
        for k, lst in enumerate(lists):
            while pos[k] < len(lst):
                item = lst[pos[k]]
                pos[k] += 1
                if item.id in taken:
                    continue
                taken.add(item.id)
                out.append(item)
                progressed = True
                break
        if not progressed:
            return out


def _actionable_key(insight: Insight) -> tuple[int, int]:
    grade = insight.evidence.grade
    assert grade is not None
    return (_ACTIONABILITY_ORDER.index(insight.actionability), trait_rules.GRADE_ORDER[grade])


def rank_actionable(sources: Sequence[Sequence[Insight]]) -> list[Insight]:
    """Rank by actionability and grade, keeping source order within a tie."""
    return sorted((insight for source in sources for insight in source
                   if insight.actionability in _ACTIONABILITY_ORDER),
                  key=_actionable_key)
