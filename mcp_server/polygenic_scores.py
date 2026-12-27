"""Catalog queries, validation and reporting for precomputed polygenic scores."""

from __future__ import annotations

import asyncio
import json
import math
import sqlite3
import sys
from collections.abc import Callable, Iterator
from contextlib import closing
from dataclasses import dataclass, field
from functools import partial
from typing import NamedTuple

from . import ancestry_inference, availability, config, prs_store, score_stability, scoring, trait_rules
from .errors import GenoscopeError, NotFound
from .page_sources import ordered_digest
from .schemas import PrsEvidence, PrsHeadline, PrsOut, PrsValidation, RankWithheldReason, RiskFactor
from .sqlite_checks import has_table


# Ordering keys end in score_id so each is total/stable -> offset pagination is safe.
_PRS_ORDER: dict[str, Callable[[RiskFactor], tuple[object, ...]]] = {
    # interpretable block first (has a percentile), most-elevated risk first; then the
    # percentile=null scores by coverage desc; score_id the final tiebreaker.
    "percentile_then_coverage": lambda f: (
        f.percentile is None, -(f.percentile or 0.0), -(f.coverage or 0.0), f.score_id),
    "coverage_desc": lambda f: (-(f.coverage or 0.0), f.score_id),
    "trait": lambda f: ((f.trait_efo or ""), f.score_id),
}
_PRS_LOW_COVERAGE = 0.95  # clears min_coverage but still incomplete -> low_coverage caveat
# A score whose in-panel sites are >= this fraction effect==ref is reference-allele-
# dominated, so without supplied callable intervals its uncalled sites can be
# assumed hom-ref (dosage 2 where effect==ref) and an extreme percentile may be a
# coverage artifact, not real signal -> "homref_sensitive" caveat. (Empirically extreme
# scores averaged ~0.33 effect==ref vs ~0.14 mid; see prs-percentile-calibration.)
_PRS_HOMREF_FRAC = 0.3
# A score whose effect allele is the REF allele at >= this fraction of in-panel sites is
# effectively an ALT-allele count, so it is sensitive to systematic genotype-calling
# differences between the user's platform (e.g. 30x DeepVariant) and the low-coverage
# 1000G phase-3 reference panel — with or without a coverage track. Seen on a real 30x
# WGS: random-orientation scores on the same sites were calibrated (null z ~ N(0,1)),
# but these were extreme 37% of the time vs 18% for others, all toward low ALT burden.
# Catalog ref_frac is bimodal (368/2,697 scores >= 0.95, only 11 in 0.7-0.95), so the
# threshold sits in the gap -> extreme percentile gets a "platform_sensitive" caveat.
# Percentile is left unchanged. Proper fix: a high-coverage panel (backlog spec
# prs-high-coverage-panel).
_PRS_PLATFORM_REF_FRAC = 0.95


class _Distribution(NamedTuple):
    lattice: list[float]
    n: int | None
    lower: list[float] | None = None
    upper: list[float] | None = None
    incomplete: bool = False


@dataclass(slots=True)
class _Candidate:
    score_id: str
    trait_reported: str | None
    trait_efo: str | None
    weight_type: str | None
    published: int | None
    topics: list[str] = field(default_factory=list)
    panels: dict[str, _Distribution] = field(default_factory=dict)
    changed_model: bool = False


class _ScoreInputs(NamedTuple):
    candidates: dict[str, _Candidate]
    distributions_current: bool
    snapshot: prs_store.ScoreSnapshot


def _prs_candidates(
    prs: sqlite3.Connection, topics: list[str] | None, score_id: str | None, trait: str | None,
) -> dict[str, _Candidate]:
    """The prs_scores rows under the filters (topic membership / score_id / trait)."""
    where, params = [], []
    if score_id:
        where.append("s.score_id=?"); params.append(score_id)
    if trait:
        # Match either an exact ontology-id token in trait_efo OR the human-readable
        # trait_reported label (case-insensitive substring). Clients rarely know the
        # catalog's exact id — and it isn't always EFO (height is OBA_VT0001253) — so a
        # plain word like "height" must still find "Height" scores.
        where.append("((',' || s.trait_efo || ',') LIKE ? "
                     "OR lower(s.trait_reported) LIKE '%' || lower(?) || '%')")
        params.append(f"%,{trait},%"); params.append(trait)
    sql = "SELECT s.* FROM prs_scores s"
    if topics:
        ph = ",".join("?" * len(topics))
        sql += (" JOIN (SELECT DISTINCT score_id FROM prs_score_topics "
                f"WHERE topic IN ({ph})) t ON t.score_id=s.score_id")
        params = list(topics) + params
    if where:
        sql += " WHERE " + " AND ".join(where)
    candidates = {}
    for row in prs.execute(sql, params):
        total = row["variants_number"]
        sid = row["score_id"]
        candidates[sid] = _Candidate(sid, row["trait_reported"], row["trait_efo"],
                                     row["weight_type"], total if type(total) is int else None)
    return candidates


def _by_score(
    prs: sqlite3.Connection, sids: list[str], sql_tmpl: str,
) -> Iterator[sqlite3.Row]:
    """Run `sql_tmpl` (a single {ph} placeholder for an IN list) over sids in chunks."""
    for i in range(0, len(sids), 900):
        chunk = sids[i:i + 900]
        ph = ",".join("?" * len(chunk))
        yield from prs.execute(sql_tmpl.format(ph=ph), chunk)


PERF_MISSING_NOTE = ("PGS Catalog performance data not built (run "
                      "build_prs_performance.py); validation omitted and grades do not "
                      "account for it")
PERF_UNREADABLE_NOTE = ("PGS Catalog performance data is unreadable (rebuild with "
                         "build_prs_performance.py); validation omitted and grades do not "
                         "account for it")


def known_population(population: str | None) -> str | None:
    """The person's superpopulation for validation purposes: `population` stripped and
    upper-cased when it is one of the five codes, else None (unknown). Used only by the
    validation logic; reference-panel selection still compares `population` as given."""
    p = (population or "").strip().upper()
    return p if p in ancestry_inference.SUPERPOPS else None


class _Evaluation(NamedTuple):
    ppm_id: str
    score_id: str
    pmid: str | None
    external: int
    ancestry: str | None
    superpop: str | None
    n_individuals: int | None
    metric: str | None
    estimate: float | None
    ci_lower: float | None
    ci_upper: float | None


def _headline_row(rows: list[_Evaluation], pop_known: str | None) -> _Evaluation:
    """D5: the evaluation matching the person's superpopulation, then one by a different
    publication, then the largest sample (NULL last), then the smallest ppm_id."""
    def key(r: _Evaluation) -> tuple[int, int, int, str]:
        n = r.n_individuals
        return (0 if pop_known and r.superpop == pop_known else 1,
                0 if r.external else 1, -(n if n is not None else -1), r.ppm_id)
    return min(rows, key=key)


def _validation_of(rows: list[_Evaluation], pop_known: str | None) -> PrsValidation:
    n_ext = sum(1 for r in rows if r.external)
    anc = sorted({(r.superpop or (r.ancestry or "").strip() or "not reported")
                  for r in rows})
    matches = None if pop_known is None else any(r.superpop == pop_known for r in rows)
    a = ", ".join(anc)
    if not rows:
        note = "no published evaluation in the PGS Catalog"
    elif matches is False:
        note = f"evaluated only in {a} samples; none in {pop_known}"
    else:
        note = f"{len(rows)} evaluations ({n_ext} by another publication) in {a}"
    head = None
    if rows:
        h = _headline_row(rows, pop_known)
        head = PrsHeadline(metric=h.metric, estimate=h.estimate,
                           ci_lower=h.ci_lower, ci_upper=h.ci_upper,
                           n=h.n_individuals, ancestry=h.ancestry,
                           external=bool(h.external), pmid=h.pmid)
    return PrsValidation(evaluations=len(rows), external_evaluations=n_ext,
                         ancestries=anc, matches_population=matches, headline=head,
                         note=note)


def _prs_validation(
    score_ids: list[str], pop_known: str | None,
) -> tuple[dict[str, PrsValidation], str | None]:
    """-> ({score_id: PrsValidation}, missing_note | None). Reads only the small
    prs_performance file (never prs_models). Presence is checked on every call, whatever
    the id list. NEVER raises: genome_summary reads NotFound(entity != 'prs') as "not
    precomputed", so a leaked NotFound here would produce a false note there."""
    try:
        with closing(config.connect_ro("prs_performance")) as pf:
            if not has_table(pf, "prs_performance"):
                return {}, PERF_MISSING_NOTE
            by: dict[str, list[_Evaluation]] = {sid: [] for sid in score_ids}
            for row in _by_score(
                    pf, list(by), "SELECT ppm_id,score_id,pmid,external,ancestry,superpop,"
                    "n_individuals,metric,estimate,ci_lower,ci_upper "
                    "FROM prs_performance WHERE score_id IN ({ph})"):
                evaluation = _Evaluation(*row)
                by[evaluation.score_id].append(evaluation)
            return {sid: _validation_of(rows, pop_known) for sid, rows in by.items()}, None
    except (GenoscopeError, sqlite3.Error, OSError):
        return {}, PERF_MISSING_NOTE
    except (TypeError, ValueError, KeyError, AttributeError):
        return {}, PERF_UNREADABLE_NOTE   # file present but its values are malformed


def _ordered(values: object) -> list[float] | None:
    if not isinstance(values, list) or not values:
        return None
    previous = -math.inf
    for value in values:
        if type(value) not in (int, float) or not -sys.float_info.max <= value <= sys.float_info.max:
            return None
        if value < previous:
            return None
        previous = value
    return values


def _decode_distribution(encoded: object, n: int | None) -> _Distribution | None:
    if not isinstance(encoded, (str, bytes)):
        return None
    try:
        values = json.loads(encoded)
    except (ValueError, RecursionError):
        return None
    if type(n) is not int or n <= 0:
        n = None
    if isinstance(values, dict):
        lattice = _ordered(values.get("lattice"))
        if not lattice:
            return None
        if "complete" in values:
            valid = (values.keys() == {"lattice", "complete"} and values["complete"] is True
                     and n is not None and n == len(lattice) <= score_stability.MAX_LATTICE)
            return _Distribution(lattice, n, incomplete=not valid)
        lower = _ordered(values.get("lower"))
        upper = _ordered(values.get("upper"))
        valid = (lower is not None and upper is not None and len(lower) == len(upper) == n
                 and type(n) is int and len(lattice) == min(n, score_stability.MAX_LATTICE)
                 and all(lo <= hi for lo, hi in zip(lower, upper, strict=True))
                 and all(lower[i] <= v <= upper[i] for i, v in
                         zip(score_stability.lattice_indices(n), lattice, strict=True)))
        return _Distribution(lattice, n, lower, upper, not valid)
    lattice = _ordered(values)
    return _Distribution(lattice, n, incomplete=True) if lattice else None


class _Rank(NamedTuple):
    coverage: float | None
    percentile: float | None
    reference: str | None
    ancestry_flag: str | None
    reason: RankWithheldReason | None
    caveats: tuple[str, ...]
    ambiguous: bool = False


def _rank(
    candidate: _Candidate, score: scoring.GenomeScore, current: bool,
    population: str | None, minimum: float,
) -> _Rank | None:
    """Filter on unrounded support and consider a panel only for an eligible rank."""
    decision = scoring.rank_eligibility(score.counts, score.mapped, candidate.published)
    if not decision.passes_filter(minimum):
        return None
    panels = candidate.panels
    caveats: list[str] = []
    pct = ref_pop = ancestry_flag = None
    ambiguous = False
    reason: RankWithheldReason | None = decision.reason
    if reason:
        caveats.append("unsupported_rank")
    if not panels:
        caveats.append("no_reference_distribution")
        reason = reason or "no_reference_distribution"
    elif not current or candidate.changed_model:
        caveats.append("reference_distribution_outdated")
        reason = reason or "reference_distribution_outdated"
    elif not reason:
        if population and population in panels:
            ref_pop = population
        else:
            ref_pop = min(panels, key=lambda q: (-(panels[q].n or 0), q))
            if population:
                ancestry_flag = "reference_population_mismatch"
        pct = decision.percentile(score.raw, panels[ref_pop].lattice, score.abs_sum)
        if population not in panels and pct is not None:
            ambiguous = any(_panel_exclusion(pct, panel, score, candidate.published, ()) is not None
                            for name, panel in panels.items()
                            if name != ref_pop and panel.n == panels[ref_pop].n)
    return _Rank(decision.coverage, pct, ref_pop, ancestry_flag, reason, tuple(caveats), ambiguous)


def _factor(
    candidate: _Candidate, score: scoring.GenomeScore, source: str | None, rank: _Rank,
) -> RiskFactor:
    """Render the raw evidence, rank and caveats, rounding only for display."""
    coverage, pct = rank.coverage, rank.percentile
    caveats = list(rank.caveats)
    if coverage is None or coverage < _PRS_LOW_COVERAGE:
        caveats.append("low_coverage")
    if score.counts.unknown_filter:
        caveats.append("unknown_filter")
    if score.palindromic:
        caveats.append("palindromic")
    if source == "estimated":
        caveats.append("estimated_coverage")
    if pct is not None and (pct >= 99 or pct <= 1):
        if source != "provided" and score.ref_frac >= _PRS_HOMREF_FRAC:
            caveats.append("homref_sensitive")
        if score.ref_frac >= _PRS_PLATFORM_REF_FRAC:
            caveats.append("platform_sensitive")
    return RiskFactor(
        score_id=candidate.score_id, trait_reported=candidate.trait_reported,
        trait_efo=candidate.trait_efo, topics=sorted(candidate.topics),
        weight_type=candidate.weight_type, raw_score=round(score.raw, 6),
        variants_used=score.counts.used, variants_mapped=score.mapped,
        variants_total=candidate.published,
        coverage=round(coverage, 4) if coverage is not None else None,
        evidence=PrsEvidence(**score.counts._asdict()), rank_withheld_reason=rank.reason,
        percentile=pct, reference_population=rank.reference, ancestry_flag=rank.ancestry_flag,
        selection_excluded_reason="ambiguous_population" if rank.ambiguous else None,
        caveats=caveats)


def _require_snapshot(sig: str, prs_path: str, catalog_ids: set[str]) -> prs_store.ScoreSnapshot:
    with closing(config.connect_ro("genome")) as gn:
        gn.execute("BEGIN")
        snapshot = prs_store.read_snapshot(gn, sig, catalog_ids)
    try:
        same_catalog = sig == prs_store.precompute_sig(prs_path)
    except OSError:
        same_catalog = False
    if not same_catalog:
        raise GenoscopeError("PRS catalog changed during lookup", entity="prs",
                             suggestion="retry the query against the new catalog")
    if snapshot is None:
        # Only the refresh path needs the POSIX lock. Keep stdio startup portable.
        from . import prs_refresh
        running = prs_refresh.refresh_prs_precompute()
        raise GenoscopeError(
            "matched PRS scores are not precomputed for the current catalog",
            entity="prs_precomputed",
            suggestion=("a background precompute for this genome was started or is already "
                        "running — retry later" if running else
                        "no background precompute was started — retry the query and, if the "
                        "error persists, run build_prs_precomputed.py for this genome "
                        "against the served prs.db"))
    return snapshot


def _load_scores(
    topics: list[str] | None, score_id: str | None, trait: str | None,
) -> _ScoreInputs | None:
    # Pin the signature before opening the catalog. A swap must never pair
    # yesterday's distributions with today's precomputed genome scores.
    prs_path = config.prs_db_path()
    try:
        sig = prs_store.precompute_sig(prs_path)
    except OSError:
        raise NotFound("prs data is not available on this server", entity="prs",
                       suggestion="set $PRS_DB to a valid path") from None
    with closing(config.connect_ro("prs")) as prs:
        prs.execute("BEGIN")
        valid = {r["topic"] for r in prs.execute(
            "SELECT DISTINCT topic FROM prs_score_topics")}
        if topics:
            bad = [t for t in topics if t not in valid]
            if bad:
                raise GenoscopeError(
                    f"unknown topic(s): {bad}", entity="topics",
                    suggestion=("read the genome://prs/topics resource and pass only "
                                f"its values; valid topics: {sorted(valid)}"))
        candidates = _prs_candidates(prs, topics, score_id, trait)
        if not candidates:
            return None
        sids = list(candidates)
        for r in _by_score(prs, sids, "SELECT score_id,topic FROM prs_score_topics "
                                       "WHERE score_id IN ({ph})"):
            candidates[r["score_id"]].topics.append(r["topic"])
        for r in _by_score(prs, sids,
                           "SELECT score_id,reference_population,stats_json,n "
                           "FROM prs_distributions WHERE score_id IN ({ph})"):
            panel = _decode_distribution(r["stats_json"], r["n"])
            if panel:
                candidates[r["score_id"]].panels[r["reference_population"]] = panel
        if has_table(prs, "prs_changed_models"):
            for (sid,) in _by_score(prs, sids, "SELECT score_id FROM prs_changed_models "
                                              "WHERE score_id IN ({ph})"):
                candidates[sid].changed_model = True
        current = prs_store.distributions_current(prs)
        catalog_ids = prs_store.catalog_score_ids(prs)

    return _ScoreInputs(candidates, current, _require_snapshot(sig, prs_path, catalog_ids))


def read_scores(
    topics: list[str] | None, score_id: str | None, trait: str | None, min_coverage: float,
    population: str | None, order_by: str, limit: int, offset: int, best_per_trait: bool = False,
) -> PrsOut:
    """Read scores without navigation hints for summary and discovery consumers."""
    pop_known = known_population(population)
    inputs = _load_scores(topics, score_id, trait)
    if inputs is None:
        _, note = _prs_validation([], pop_known)
        return PrsOut(total_matches=0, factors=[], notes=[note] if note else [])

    snapshot = inputs.snapshot
    factors = []
    for sid, candidate in inputs.candidates.items():
        score = snapshot.scores[sid]
        rank = _rank(candidate, score, inputs.distributions_current, population, min_coverage)
        if rank is not None:
            factors.append(_factor(candidate, score, snapshot.source, rank))

    # PGS Catalog evaluations (separate small file; absent -> validation null, grades as
    # before, one note). Looked up for every surviving factor because the new caveats feed
    # the grade, which the per-trait collapse below ranks by.
    vals, perf_note = _prs_validation([f.score_id for f in factors], pop_known)
    return _page(inputs, factors, vals, perf_note, order_by, limit, offset, best_per_trait)


RANGE_NOTE = ("A raw percentile of 0 or 100 lies outside the reference range and can "
              "indicate a scoring artifact.")


def exclusion_note(count: int) -> str:
    return (f"{count} ranked score(s) excluded from trait comparison despite "
            f"{scoring.MIN_SUPPORTED_PERCENT}% or greater support. Unresolved weights or "
            "caveats prevent reliable selection. Inspect selection_excluded_reason with "
            "polygenic_scores(best_per_trait=False).")


def _panel_exclusion(
    percentile: float | None, panel: _Distribution | None, score: scoring.GenomeScore,
    published: int | None, caveats: tuple[str, ...] | list[str],
) -> score_stability.SelectionBlock | None:
    bounds = score.bounds and score.bounds.near(score.raw, panel.lattice if panel else [])

    def excluded(values: list[float]) -> score_stability.SelectionBlock | None:
        return score_stability.exclusion(
            percentile, caveats, trait_rules.PRS_KNOWN_CAVEATS, score.mapped,
            published, bounds, partial(scoring.window_rank, values))

    reason = excluded(panel.lattice if panel else [])
    if reason or not panel or percentile is None or score_stability.rank_class(percentile) == "central":
        return reason
    if panel.incomplete:
        return "panel_tail_unproved"
    for values in (panel.lower, panel.upper):
        if values is None:
            continue
        if excluded(values):
            return "panel_tail_unproved"
        if len(values) > len(panel.lattice):
            sampled = [values[i] for i in score_stability.lattice_indices(len(values))]
            if excluded(sampled):
                return "panel_tail_unproved"
    return None


def _bound_grade(f: RiskFactor, panel: _Distribution, score: scoring.GenomeScore,
                 supplied: bool) -> None:
    """Bound the artifact flags used by selection over possible displayed ranks."""
    b = score.bounds and score.bounds.near(score.raw, panel.lattice)
    if (b is None or f.percentile is None or score.ref_frac < _PRS_HOMREF_FRAC
            or (supplied and score.ref_frac < _PRS_PLATFORM_REF_FRAC)
            or (b.low == b.high and panel.lower is None)):
        return
    if f.selection_excluded_reason not in (None, "homref_sensitive"):
        return
    def sampled(values: list[float] | None) -> list[float]:
        if values is None:
            return panel.lattice
        if len(values) == len(panel.lattice):
            return values
        return [values[i] for i in score_stability.lattice_indices(len(values))]

    if panel.incomplete:
        low, high = 0., 100.
    else:
        widest = score_stability.tie_tolerance(b.max_scale)
        smallest = score_stability.tie_tolerance(b.min_scale)
        low = scoring.window_rank(sampled(panel.upper), b.low - widest, b.low + smallest)
        high = scoring.window_rank(sampled(panel.lower), b.high - smallest, b.high + widest)
    if low >= 99 or high <= 1 or (1 < low <= high < 99):
        return
    # Some completions remove the artifact cap and others impose it. Compare
    # the best possible challenger against the assured grade of each rival.
    clean = [c for c in f.caveats if c not in ("platform_sensitive", "homref_sensitive")]
    f._possible_grade = trait_rules.grade_prs(clean, f.ancestry_flag)
    if not supplied:
        f.selection_excluded_reason = f.selection_excluded_reason or "stability_unproved"
    else:
        f._assured_grade = trait_rules.grade_prs([*clean, "platform_sensitive"], f.ancestry_flag)


def _page(
    inputs: _ScoreInputs, factors: list[RiskFactor], vals: dict[str, PrsValidation],
    perf_note: str | None, order_by: str, limit: int, offset: int, best_per_trait: bool,
) -> PrsOut:
    """Apply validation before grading and bind the page to the complete sorted order."""
    for f in factors:
        v = vals.get(f.score_id)
        f.validation = v
        if v and v.evaluations == 0:
            f.caveats.append("no_published_evaluation")
        elif v and v.matches_population is False:
            f.caveats.append("not_evaluated_in_population")
        panels = inputs.candidates[f.score_id].panels
        panel = panels.get(f.reference_population) if f.reference_population else None
        f.selection_excluded_reason = f.selection_excluded_reason or _panel_exclusion(
            f.percentile, panel, inputs.snapshot.scores[f.score_id], f.variants_total, f.caveats)
        if panel:
            _bound_grade(f, panel, inputs.snapshot.scores[f.score_id], inputs.snapshot.source == "provided")
        f.selection_eligible = f.selection_excluded_reason is None
    notes = [perf_note] if perf_note else []
    ranked_excluded = sum(f.percentile is not None and not f.selection_eligible for f in factors)
    if ranked_excluded:
        notes.append(exclusion_note(ranked_excluded))
    if any(f.percentile in (0, 100) for f in factors):
        notes.append(RANGE_NOTE)
    if any(f.evidence.supplied_reference for f in factors):
        notes.append("Reference dosages inferred from supplied callable intervals are held "
                     "fixed for selection.")
    kept, disputed = trait_rules.select_traits(factors, trait_rules.prs_grade)
    if disputed:
        notes.append(f"{disputed} disputed trait(s) have equally supported scores in opposite "
                     "tails. Inspect both scores with best_per_trait=False.")
    if best_per_trait:
        withheld = sum(f.percentile is None for f in factors)
        if withheld:
            notes.append(f"{withheld} score(s) without percentiles excluded before selection. "
                         "Inspect polygenic_scores(best_per_trait=False) for withholding reasons.")
        for f, k in kept:
            f.other_scores_for_trait = k
        factors = [f for f, _ in kept]
        if any(k > 0 for _, k in kept):
            notes.append("results collapsed to one score per trait (the best-graded, then "
                         "highest coverage); call without best_per_trait for every score "
                         "of a trait (see other_scores_for_trait)")
    factors.sort(key=_PRS_ORDER[order_by])
    out = PrsOut(total_matches=len(factors), ranked_excluded=ranked_excluded, disputed_traits=disputed,
                 factors=factors[offset:offset + limit], notes=notes)
    out._revision = inputs.snapshot.revision
    out._page_order = ordered_digest(f.score_id for f in factors)
    if any(f.evidence.assumed or f.evidence.imputed or f.evidence.unusable for f in out.factors):
        out.notes.append("Raw sums can include assumed references, frequency imputation and "
                         "zero for unusable terms. Only observed calls and references inferred "
                         "from supplied callable intervals count toward coverage.")
    if any(f.evidence.unknown_filter for f in out.factors):
        out.notes.append("Some explicit genotypes have no recorded FILTER in the genome database. "
                         "Their filter status could not be verified.")
    return out


async def polygenic_scores(topics: list[str] | str | None = None,
                           score_id: str | None = None, trait: str | None = None,
                           min_coverage: float = 0.0, population: str | None = None,
                           order_by: str = "percentile_then_coverage",
                           limit: int = 25, offset: int = 0,
                           best_per_trait: bool = False) -> PrsOut:
    if order_by not in _PRS_ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_PRS_ORDER)}")
    if isinstance(topics, str):
        topics = [topics]
    limit = max(1, min(int(limit), 100))
    offset = max(0, int(offset))
    return await asyncio.to_thread(
        _polygenic_scores_hooked, topics, score_id, trait, float(min_coverage), population,
        order_by, limit, offset, bool(best_per_trait))


def _polygenic_scores_hooked(
    topics: list[str] | None, score_id: str | None, trait: str | None, min_coverage: float,
    population: str | None, order_by: str, limit: int, offset: int, best_per_trait: bool = False,
) -> PrsOut:
    out = read_scores(topics, score_id, trait, min_coverage, population,
                      order_by, limit, offset, best_per_trait)
    if out.factors:
        if not population and availability.has_pop_freq():
            out.next.append("infer_ancestry()")
        pop = (population or "").strip().upper()
        out.next.append("discover(lens='polygenic_extremes', population=%r)" % pop
                        if pop in ancestry_inference.SUPERPOPS else "discover(lens='polygenic_extremes')")
    return out
