"""Catalog queries, validation and reporting for precomputed polygenic scores."""

from __future__ import annotations

import asyncio
import json
import sqlite3
from collections.abc import Iterator
from contextlib import closing

from . import ancestry_inference, availability, config, prs_store, scoring, trait_rules
from .coverage import coverage_source
from .errors import GenoscopeError, NotFound
from .schemas import PrsHeadline, PrsOut, PrsValidation, RiskFactor
from .sqlite_checks import has_table


# Ordering keys end in score_id so each is total/stable -> offset pagination is safe.
_PRS_ORDER = {
    # interpretable block first (has a percentile), most-elevated risk first; then the
    # percentile=null scores by coverage desc; score_id the final tiebreaker.
    "percentile_then_coverage": lambda f: (
        f.percentile is None, -(f.percentile or 0.0), -(f.coverage or 0.0), f.score_id),
    "coverage_desc": lambda f: (-(f.coverage or 0.0), f.score_id),
    "trait": lambda f: ((f.trait_efo or ""), f.score_id),
}
_PRS_LOW_COVERAGE = 0.95  # clears min_coverage but still incomplete -> low_coverage caveat
# A score whose in-panel sites are >= this fraction effect==ref is reference-allele-
# dominated, so on a genome WITHOUT a callable-regions track its uncalled sites are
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


def _prs_candidates(
    prs: sqlite3.Connection, topics: list[str] | None, score_id: str | None, trait: str | None,
) -> list[sqlite3.Row]:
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
    return prs.execute(sql, params).fetchall()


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


def _headline_row(rows: list[sqlite3.Row], pop_known: str | None) -> sqlite3.Row:
    """D5: the evaluation matching the person's superpopulation, then one by a different
    publication, then the largest sample (NULL last), then the smallest ppm_id."""
    def key(r: sqlite3.Row) -> tuple[int, int, int, str]:
        n = r["n_individuals"]
        return (0 if pop_known and r["superpop"] == pop_known else 1,
                0 if r["external"] else 1, -(n if n is not None else -1), r["ppm_id"])
    return min(rows, key=key)


def _validation_of(rows: list[sqlite3.Row], pop_known: str | None) -> PrsValidation:
    n_ext = sum(1 for r in rows if r["external"])
    anc = sorted({(r["superpop"] or (r["ancestry"] or "").strip() or "not reported")
                  for r in rows})
    matches = None if pop_known is None else any(r["superpop"] == pop_known for r in rows)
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
        head = PrsHeadline(metric=h["metric"], estimate=h["estimate"],
                           ci_lower=h["ci_lower"], ci_upper=h["ci_upper"],
                           n=h["n_individuals"], ancestry=h["ancestry"],
                           external=bool(h["external"]), pmid=h["pmid"])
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
            by: dict[str, list[sqlite3.Row]] = {sid: [] for sid in score_ids}
            ids = list(by)
            for i in range(0, len(ids), 900):
                chunk = ids[i:i + 900]
                ph = ",".join("?" * len(chunk))
                for r in pf.execute(
                        "SELECT ppm_id,score_id,pmid,external,ancestry,superpop,"
                        "n_individuals,metric,estimate,ci_lower,ci_upper "
                        f"FROM prs_performance WHERE score_id IN ({ph})", chunk):
                    by[r["score_id"]].append(r)
            return {sid: _validation_of(rows, pop_known) for sid, rows in by.items()}, None
    except (GenoscopeError, sqlite3.Error, OSError):
        return {}, PERF_MISSING_NOTE
    except (TypeError, ValueError, KeyError, AttributeError):
        return {}, PERF_UNREADABLE_NOTE   # file present but its values are malformed


def read_scores(
    topics: list[str] | None, score_id: str | None, trait: str | None, min_coverage: float,
    population: str | None, order_by: str, limit: int, offset: int, best_per_trait: bool = False,
) -> PrsOut:
    """Read scores without navigation hints for summary and discovery consumers."""
    pop_known = known_population(population)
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
        scores = _prs_candidates(prs, topics, score_id, trait)
        if not scores:
            _, note = _prs_validation([], pop_known)
            return PrsOut(total_matches=0, factors=[], notes=[note] if note else [])
        sids = [r["score_id"] for r in scores]
        topic_map: dict[str, list[str]] = {}
        for r in _by_score(prs, sids, "SELECT score_id,topic FROM prs_score_topics "
                                       "WHERE score_id IN ({ph})"):
            topic_map.setdefault(r["score_id"], []).append(r["topic"])
        dists: dict[str, dict[str, tuple[list[float], int | None]]] = {}
        for r in _by_score(prs, sids,
                           "SELECT score_id,reference_population,stats_json,n "
                           "FROM prs_distributions WHERE score_id IN ({ph})"):
            try:
                lat = json.loads(r["stats_json"])
            except (TypeError, json.JSONDecodeError):
                continue
            if not isinstance(lat, list) or not lat:
                continue  # no rank for an empty panel, even if a row exists
            dists.setdefault(r["score_id"], {})[r["reference_population"]] = (lat, r["n"])
        dists_current = prs_store.distributions_current(prs)

    # Raw scores are precomputed per-genome by build_prs_precomputed (stamped with this
    # catalog's signature), so the query is a keyed lookup — never the multi-million-row
    # prs_models scan + genome position-join that used to hang. A score with no fresh
    # precompute is skipped (graceful degradation); but if NONE of the matched scores are
    # precomputed, the precompute is stale/absent for this catalog — that's an operator
    # error, not "no matches", so we raise instead of silently returning empty.
    try:
        same_catalog = sig == prs_store.precompute_sig(prs_path)
    except OSError:
        same_catalog = False
    if not same_catalog:
        raise GenoscopeError("PRS catalog changed during lookup", entity="prs",
                             suggestion="retry the query against the new catalog")
    pre: dict[str, sqlite3.Row] = {}
    with closing(config.connect_ro("genome")) as gn:
        # A concurrent coverage update also invalidates the precompute. Read both
        # from a single snapshot so new coverage cannot bless stale scores.
        gn.execute("BEGIN")
        # A callable-regions track means no-coverage sites were mean-imputed (not assumed
        # hom-ref) at precompute, so percentiles are calibrated. Without it, reference-
        # allele-dominated scores (high precomputed ref_frac) can be skewed toward the
        # extremes by the hom-ref assumption -> flag with a "homref_sensitive" caveat.
        has_callable = has_table(gn, "callable_regions")
        estimated = has_callable and coverage_source(gn) == "estimated"
        try:
            pre = {r["score_id"]: r for r in gn.execute(prs_store.PRECOMPUTED_SQL, (sig,))}
        except sqlite3.OperationalError:
            pass  # missing or incomplete table -> request a fresh precompute below
    if not any(sid in pre for sid in sids):
        # A deploy or catalog swap can invalidate scores. Trigger the refresh
        # without promising a completion time.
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

    factors = []
    for s in scores:
        sid = s["score_id"]
        p = pre.get(sid)
        if p is None:
            continue  # not precomputed for this catalog signature -> skip
        raw = p["raw_score"]
        used, mapped = p["variants_used"], p["variants_mapped"]
        palindromic = bool(p["palindromic"])
        total = s["variants_number"] or mapped or 1
        coverage = used / total if total else 0.0
        if coverage < min_coverage:
            continue  # too sparse for even an imputed score to be trustworthy
        pct = ref_pop = ancestry_flag = None
        caveats: list[str] = []
        sd = dists.get(sid, {})
        if sd and not dists_current:
            # Built by older scoring code (prs_meta): imputes differently from the genome
            # side, so a percentile would be miscalibrated — withhold it until prs.db is
            # rebuilt (build_prs_distributions --fill-eaf).
            caveats.append("reference_distribution_outdated")
        elif sd:
            if population and population in sd:
                ref_pop = population
            else:
                ref_pop = max(sd, key=lambda q: sd[q][1] or 0)  # most-populated panel
                if population:
                    ancestry_flag = "reference_population_mismatch"
            pct = scoring.prs_percentile(raw, sd[ref_pop][0], p["abs_sum"])
        else:
            caveats.append("no_reference_distribution")
        if coverage < _PRS_LOW_COVERAGE:
            caveats.append("low_coverage")
        if palindromic:
            caveats.append("palindromic")
        # Without measured coverage, missing sites scored as reference can
        # generate a spurious extreme when the reference is the effect allele.
        if estimated:
            caveats.append("estimated_coverage")
        if ((not has_callable or estimated) and pct is not None
                and (pct >= 99 or pct <= 1) and p["ref_frac"] >= _PRS_HOMREF_FRAC):
            caveats.append("homref_sensitive")
        # Reference-allele-dominated + extreme: uncertain regardless of coverage track
        # (platform vs low-coverage-panel calling differences), see _PRS_PLATFORM_REF_FRAC.
        if (pct is not None and (pct >= 99 or pct <= 1)
                and p["ref_frac"] >= _PRS_PLATFORM_REF_FRAC):
            caveats.append("platform_sensitive")
        factors.append(RiskFactor(
            score_id=sid, trait_reported=s["trait_reported"], trait_efo=s["trait_efo"],
            topics=sorted(topic_map.get(sid, [])), weight_type=s["weight_type"],
            raw_score=round(raw, 6), variants_used=used, variants_mapped=mapped,
            variants_total=total, coverage=round(coverage, 4), percentile=pct,
            reference_population=ref_pop, ancestry_flag=ancestry_flag, caveats=caveats))

    # PGS Catalog evaluations (separate small file; absent -> validation null, grades as
    # before, one note). Looked up for every surviving factor because the new caveats feed
    # the grade, which the per-trait collapse below ranks by.
    vals, perf_note = _prs_validation([f.score_id for f in factors], pop_known)
    for f in factors:
        v = vals.get(f.score_id)
        if v is None:
            continue
        f.validation = v
        if v.evaluations == 0:
            f.caveats.append("no_published_evaluation")
        elif v.matches_population is False:
            f.caveats.append("not_evaluated_in_population")
    notes = [perf_note] if perf_note else []
    if best_per_trait:
        kept = trait_rules.collapse_best_per_trait(factors, trait_rules.prs_grade)
        for f, k in kept:
            f.other_scores_for_trait = k
        factors = [f for f, _ in kept]
        if any(k > 0 for _, k in kept):
            notes.append("results collapsed to one score per trait (the best-graded, then "
                         "highest coverage); call without best_per_trait for every score "
                         "of a trait (see other_scores_for_trait)")
    factors.sort(key=_PRS_ORDER[order_by])
    return PrsOut(total_matches=len(factors), factors=factors[offset:offset + limit],
                  notes=notes)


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
