"""Summarize one selected genome and its available annotations."""

from __future__ import annotations

import asyncio
import logging
import sqlite3
from contextlib import closing

from . import (ancestry_inference, config, frequencies, retrieval, summary_checks, trait_panel,
               trait_rules)
from . import findings
from . import polygenic_scores as prs_feature
from .coverage import coverage_source
from .errors import GenoscopeError, NotFound
from .schemas import (AncestrySummary, AnnotationSummary, CoverageSummary, FrequencyBands,
                      FrequencyPopulation, FrequencySummary, GenomeSummaryOut, SnpediaCounts,
                      SummarySubject)
from .sqlite_checks import has_table
from .variant_stats import (VariantStats, fold_stats, int_or_none, meta_values, stored_stats,
                            variant_stats)


_log = logging.getLogger("genoscope.tools")


def _coverage(gn: sqlite3.Connection) -> CoverageSummary:
    if not has_table(gn, "callable_regions"):
        return CoverageSummary(
            available=False,
            note="no coverage track for this genome: a site absent from the variant "
                 "list may be homozygous reference or may not have been sequenced, "
                 "and the two cannot be told apart")
    cov = low = 0
    for r in gn.execute("SELECT status, SUM(end-start+1) FROM callable_regions "
                        "GROUP BY status"):
        if r[0] == "callable":
            cov += r[1] or 0
        else:
            low += r[1] or 0
    if cov + low == 0:
        return CoverageSummary(available=True, callable_bases=0,
                               low_or_no_coverage_bases=0,
                               note="the coverage track is present but lists no regions")
    return CoverageSummary(
        available=True, callable_bases=cov, low_or_no_coverage_bases=low,
        fraction_callable=round(cov / (cov + low), 4),
        note=("coverage is estimated from nearby VCF depths, not measured at each site"
              if coverage_source(gn) == "estimated" else
              "coverage is measured over the listed regions only"))


def _annotation(notes: list[str]) -> AnnotationSummary:
    """Live annotation counts; each part degrades on GenoscopeError only (spec 1.5)."""
    snp = pgs = withheld = excluded = disputed = arts = anc = None
    try:
        with closing(config.connect_ro("snpedia")) as sn:
            has_gt = has_table(sn, "genotype_attrs")
            has_gs = has_gt and has_table(sn, "genoset_attrs")
    except NotFound:
        has_gt = has_gs = False
    if has_gt:
        try:
            pairs, _, _ = findings.carried_genotypes(None, None, None, None, None, None)
            d = [trait_rules.direction(f.repute) for f, _ in pairs]
            firing = len(findings.genoset_findings(None, None, None, None)) if has_gs else None
            if not has_gs:
                notes.append("genoset rules are not available in this SNPedia build; "
                             "firing genosets were not evaluated")
            snp = SnpediaCounts(
                genotypes_carried=len(pairs), good=d.count("good"), bad=d.count("bad"),
                other_repute=d.count("unknown"),
                magnitude_ge_1=sum(1 for f, _ in pairs if (f.magnitude or 0) >= 1),
                genosets_firing=firing)
        except GenoscopeError:
            notes.append("SNPedia data is not available")
    else:
        notes.append("SNPedia data is not available")
    try:
        scores = prs_feature.read_scores(
            None, None, None, 0.0, None, "coverage_desc", 10 ** 9, 0)
        pgs = sum(f.percentile is not None for f in scores.factors)
        withheld = scores.total_matches - pgs
        disputed = scores.disputed_traits
        excluded = scores.ranked_excluded
        if excluded:
            notes.append("With the default reference panel, " + prs_feature.exclusion_note(excluded))
        if withheld:
            notes.append(f"Percentiles withheld for {withheld} polygenic score(s). "
                         "See polygenic_scores() for evidence counts and reasons.")
    except NotFound as e:
        notes.append("no polygenic score catalog on this server" if e.entity == "prs"
                     else "polygenic scores are not precomputed for this genome")
    except GenoscopeError:
        notes.append("polygenic scores are not precomputed for this genome")
    try:
        with retrieval.pubmed() as pm:
            arts = pm.execute("SELECT count(*) FROM articles").fetchone()[0]
    except GenoscopeError:
        pass
    if arts is None:
        notes.append("no literature corpus for this genome")
    try:
        a = ancestry_inference.infer_population()
        anc = AncestrySummary(superpopulation=a.superpopulation,
                              confidence=a.confidence, markers_used=a.markers_used)
        if a.superpopulation is None:
            notes.append("ancestry could not be inferred: too few ancestry-informative "
                         "markers in the genome")
    except GenoscopeError:
        notes.append("ancestry inference is not available: no ancestry frequency "
                     "table on this server")
    return AnnotationSummary(snpedia=snp, polygenic_scores_evaluated=pgs,
                             polygenic_scores_withheld=withheld,
                             polygenic_scores_ranked_excluded=excluded,
                             polygenic_scores_disputed_traits=disputed,
                             literature_articles=arts, ancestry=anc)


def _frequency_summary(
    stats: VariantStats, state: frequencies.FreqState | None, anc: AncestrySummary | None,
    notes: list[str],
) -> FrequencySummary | None:
    """The `frequency` section from the stats' band counts, the build's stamps and the
    ancestry already inferred for this response. None (plus a note) when not built."""
    fq = stats.get("frequency")
    try:
        if not fq or state is None:
            raise ValueError("not built")
        pop = None
        if anc is None:
            notes.append("population view unavailable: ancestry inference is not "
                         "available on this server")
        elif anc.superpopulation is None or anc.superpopulation not in fq:
            notes.append("population view unavailable: ancestry could not be inferred")
        else:
            pop = FrequencyPopulation(superpopulation=anc.superpopulation,
                                      confidence=anc.confidence,
                                      bands=FrequencyBands.model_validate(fq[anc.superpopulation]))
        return FrequencySummary(
            source=state.source, samples=state.samples, built_at=state.built_at,
            wording=frequencies.not_seen_sentence(state.samples),
            rows=stats["row_count"], overall=FrequencyBands.model_validate(fq["overall"]),
            population=pop, notes=[frequencies.INDEL_CAVEAT[0].upper()
                                   + frequencies.INDEL_CAVEAT[1:] + "."])
    except (ValueError, TypeError, KeyError):
        notes.append(frequencies.NOT_BUILT_NOTE)
        return None


def _pgx_bundle_loads() -> bool:
    """Whether the pharmacogenomics bundle parses, without calling any gene (D10). A
    cheap check: `load_bundle` caches on (path, mtime)."""
    try:
        from . import pgx  # Defer registration until server.py has loaded all adapters.
        pgx.load_bundle()
        return True
    except GenoscopeError:
        return False
    except Exception:                       # noqa: BLE001 — an optional hint
        _log.exception("pharmacogenomics bundle check failed")
        return False


def _any_highlights_source(annotation: AnnotationSummary) -> bool:
    """`discover()` is offered when ANY source of the default deck works (D10), not only
    SNPedia: the deck is a blend, so one working source already makes it useful."""
    return bool(annotation.snpedia is not None
                or trait_panel.load_panel().traits
                or (annotation.polygenic_scores_evaluated or 0) > 0
                or _pgx_bundle_loads())


def _genome_summary() -> GenomeSummaryOut:
    notes: list[str] = []
    with closing(config.connect_ro("genome")) as gn:       # NotFound -> standard ErrorOut
        # Keep the frequency counts, catalog stamps and coverage on one SQLite snapshot.
        if not gn.in_transaction:
            gn.execute("BEGIN")
        meta = meta_values(gn)
        stats = stored_stats(gn, meta.get("genome_summary_stats"))
        if stats is None:
            stats = variant_stats(gn)
            notes.append(summary_checks.LIVE_NOTE)
        coverage = _coverage(gn)
        try:
            fstate = frequencies.freq_state(gn)
        except sqlite3.Error:
            fstate = None
    counts, sx, quality = fold_stats(stats, no_rsid_note=summary_checks.NO_RSID_NOTE)
    mt, mr = int_or_none(meta.get("total_variants")), int_or_none(
        meta.get("variants_with_rsid"))
    if mt is not None and mr is not None and (
            mt != counts.total or mt - mr != counts.no_rsid):
        notes.append(f"meta totals (total_variants={mt}, variants_with_rsid={mr}) "
                     f"differ from the scanned counts (total={counts.total}, "
                     f"no_rsid={counts.no_rsid}); the scanned counts are reported")
    parts = [(meta.get(k) or "") for k in
             ("subject_name", "subject_sex", "subject_age")]
    if any(p.strip() for p in parts):
        name, sex, age = (p if p.strip() else None for p in parts)
        subject = SummarySubject(
            name=name, sex=sex, age=age,
            line=", ".join(x for x in (name, sex, f"age {age}" if age else None) if x))
    else:
        subject = None
        notes.append("subject details are not recorded in this genome")
    sex_check = summary_checks.sex_check(sx, meta.get("subject_sex"))
    annotation = _annotation(notes)
    frequency = _frequency_summary(stats, fstate, annotation.ancestry, notes)
    nxt = []
    if _any_highlights_source(annotation):
        nxt.append("discover()")
    if trait_panel.load_panel().traits:    # the fun lens needs only the panel and the genome
        nxt.append("discover(lens='fun')")
    if annotation.snpedia is not None:
        nxt.append("discover(lens='good_news')")
    if (annotation.polygenic_scores_evaluated or 0) > 0:
        nxt.append("discover(lens='polygenic_extremes')")
    return GenomeSummaryOut(subject=subject, variants=counts, sex_check=sex_check,
                            call_quality=quality, coverage=coverage,
                            annotation=annotation, frequency=frequency, notes=notes,
                            next=nxt[:3])


async def genome_summary() -> GenomeSummaryOut:
    return await asyncio.to_thread(_genome_summary)
