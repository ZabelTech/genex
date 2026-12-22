"""Guarded public MCP adapters for the seven local tool families."""

from __future__ import annotations

from . import ancestry, discovery, findings, literature, variant_lookup
from . import genome_summary as summary_feature
from . import polygenic_scores as prs_feature
from .app import mcp
from .schemas import (AncestryOut, DiscoverOut, ErrorOut, FindingsOut, GenomeSummaryOut,
                      LiteratureOut, PrsOut, VariantsOut)
from .scoring import MIN_SUPPORTED_PERCENT
from .tool_guard import tool_guard


@mcp.tool()
@tool_guard
async def query_variant(rsid: str | None = None, chrom: str | None = None,
                        pos: int | None = None,
                        build: str = "GRCh37") -> VariantsOut | ErrorOut:
    """Use when you need the raw call at one site: the person's genotype for a known
    rsID or position, to check a finding or answer "do I carry X?". Milliseconds.
    Returns every matching record (usually one), PASS rows first: ref/alt, genotype
    (`gt`), depth (`dp`), genotype quality (`gq`), `qual`, `filter`, a `frequency`
    object and `next` calls. Only catalog matches supply `rsid`. The unverified
    `submitted_id` is provenance only. Check `rsid_status`, `rsid_source` and
    `rsid_bundle` for annotation evidence. A position can hold several co-located
    records. An rsID miss retries compatible GRCh37 alleles. Without a variant,
    `status` and `region_mean_dp` distinguish `homozygous_reference` from `no_coverage`,
    `filtered` (failed call), `estimated_coverage` (interpolated depth) and `deleted` (a
    called deletion covers the site, `next` names it). Only the first is a genotype.
    `frequency` holds the 1000 Genomes allele frequency overall and by superpopulation,
    or a status of `not_seen`, `no_reference` (contig not covered, e.g. chrM) or
    `not_built`; unseen is not proof of a new variant.
    Parameters: `rsid` (digits, optional 'rs' prefix), or both `chrom` and `pos` (1-based);
    all three default to none.
    `build` (default 'GRCh37', the genome's own build) is the build of a supplied
    chrom/pos; 'GRCh38' is lifted to GRCh37 first and `lifted_from` records the input.
    rsIDs are never lifted.
    Failures: neither form given -> error "provide either rsid, or both chrom and pos".
    No record and no coverage track -> `not_found`, which is not proof of absence
    either. An unmappable GRCh38 coordinate -> `not_found`, never a wrong-build hit.
    Limits are in the server instructions."""
    return await variant_lookup.query_variant(rsid, chrom, pos, build)


@mcp.tool()
@tool_guard
async def query_findings(rsid: str | None = None, gene: str | None = None,
                         chrom: str | None = None,
                         min_magnitude: float | None = None,
                         max_magnitude: float | None = None,
                         repute: str | None = None,
                         keyword: list[str] | str | None = None,
                         limit: int = 25, offset: int = 0,
                         order_by: str = "magnitude_desc",
                         clump: bool = False,
                         include_retracted: bool = True,
                         population: str | None = None,
                         genoset: str | None = None, *,
                         continuation: str | None = None) -> FindingsOut | ErrorOut:
    """Use when you want the person's annotated genotypes for an rsID, gene, chromosome,
    genoset or keyword. For open-ended "what is interesting" use `discover`: this sorts
    by SNPedia magnitude, a wiki editor's subjective score.
    About 6s, the slowest drill-down.
    Returns `Finding`s by `type`: "snpedia" (an annotated genotype carried: id=rsID,
    magnitude, repute, cited `pmids`, `call` with dp/gq/filter, `low_confidence`);
    "genoset" (a SNPedia rule over several genotypes that fires; only without
    rsid/gene/chrom); and, with `keyword`, "pmid" (a matching paper a carried
    variant cites: id=PMID, `variant_id`, `evidence_tier` 1-4, `evidence_label`).
    `content` is plain text, `total_matches` the full count; results carry `next`.
    Parameters default to none unless noted. `rsid` (digits, optional 'rs' prefix, uncapped alone);
    `gene` (dbSNP symbol); `chrom`; `genoset` ('gs123', that rule alone, by-id);
    `min_magnitude`/`max_magnitude`; `repute` ('Good' or 'Bad', case-insensitive);
    `keyword`, a string or a list (items OR'd, words within an item AND'd), which
    snpedia and genoset findings must match too; `population` EUR/EAS/AFR/SAS/AMR from
    `infer_ancestry`, adding `population_geno_freq`, a `rarity_phrase` to quote as given
    and `frequency_flag`; `limit` 25, clamped 1-100, + `offset` 0 (copy `continuation` from `more_results`);
    `order_by`
    'magnitude_desc' (default), 'magnitude_asc', 'gene', 'chrom_pos'; `clump` false
    (uses the population's LD map, default EUR, or warns and leaves sites ungrouped);
    `include_retracted` true, flagged `retracted`;
    false drops them, counted.
    Keyword terms are MeSH (`genome://mesh`); retry a lay term with the clinical name.
    Limits, clumping included, are in the server instructions.
    Failures: invalid `order_by` -> the choices; a bad, unknown or site-filtered
    `genoset` -> error; `keyword` matching nothing -> no findings plus a `suggestion`; an
    unknown `repute` matches nothing and an unknown `population` adds no frequency
    fields, neither rejected."""
    return await findings.query_findings(
        rsid, gene, chrom, min_magnitude, max_magnitude, repute, keyword, limit, offset, order_by,
        clump, include_retracted, population, genoset)


@mcp.tool()
@tool_guard
async def infer_ancestry() -> AncestryOut | ErrorOut:
    """Use when the person asks about their ancestry, or when how common a finding is
    depends on it. Estimates the most likely superpopulation (AFR, AMR, EAS, EUR or SAS)
    locally, by naive Bayes over SNPedia's HapMap genotype frequencies. About a second.
    No parameters. Returns `superpopulation` and `confidence`, the `runner_up`, all five
    `posteriors`, `markers_used`, a `note` and `next` calls.
    Treat it as a hint, not a label: it works only at superpopulation level, its markers
    are correlated so the confidence is overstated, and real people are often admixed.
    Pass the result as `population=` to `query_findings` (rarity phrases and frequency
    flags), `discover` or `polygenic_scores` (the reference panel).
    `genome_summary` already includes this estimate; `lineage` goes deeper.
    Failures: with too few informative markers `superpopulation` is null and the `note`
    says so, which is not a tool error. Limits are in the server instructions."""
    return await ancestry.infer_ancestry()


@mcp.tool()
@tool_guard
async def search_literature(query: list[str] | str | None = None,
                            max_results: int = 10,
                            include_abstract: bool = True, pmid: str | None = None,
                            offset: int = 0,
                            include_retracted: bool = True,
                            order_by: str = "relevance", *,
                            continuation: str | None = None) -> LiteratureOut | ErrorOut:
    """Use when you need the paper behind a claim: fetch a PMID a result cites, or
    search the local literature on a topic. Local only, about a second; the mirror is a
    subset of PubMed, so say so when it has nothing.
    `pmid` fetches one article from the whole mirror (the `genome://literature/{pmid}`
    record; exempt from the response cap). `query` searches title, abstract and MeSH
    terms but returns only papers whose full text is cached locally, so an empty result
    is weak evidence of absence; papers cited by the person's variants are better
    reached with `query_findings(keyword=...)`. An article carries title, journal, year,
    authors, PMID, DOI, abstract, a BM25 `score` (query only) and `evidence_tier` 1-4
    with a plain-words `evidence_label` for saying how strong it is; `has_fulltext`
    only means a PMCID exists.
    Parameters: `query`, default none, a string or a list (items OR'd, words within an
    item AND'd); `pmid`, default none, digits with or without a 'PMID:' prefix;
    `order_by` 'relevance' (default), 'year' or 'evidence'; `max_results` 10, clamped
    1-50, + `offset` 0 page `query` (copy `continuation` from `more_results`); `include_abstract` true;
    `include_retracted` true, flagged `retracted`; false drops them, counted.
    A lay `query` term that finds nothing should be retried with the clinical name.
    Failures: neither `query` nor `pmid` -> "provide query or pmid"; a malformed
    `pmid` -> error with an example; an invalid `order_by` -> error listing the choices;
    a `query` matching nothing -> no articles plus a `suggestion`."""
    return await literature.search_literature(
        query, max_results, include_abstract, pmid, offset, include_retracted, order_by)


@mcp.tool(
    description=f"""Use when the person asks about the polygenic score for a specific trait or
    condition, or a topic's scores. For "where do I stand out" across all traits use
    `discover(lens='polygenic_extremes')` (tails and `base_rate`). Under a second.
    Returns one `RiskFactor` per PGS Catalog score: `raw_score` (weight x effect-allele
    count, OR/HR in log space), `evidence` counts and supported `coverage`.
    A `percentile` needs a current panel and at least {MIN_SUPPORTED_PERCENT}% of published
    variants observed or supported by supplied callable intervals, before rounding.
    Estimated depth, assumptions and imputation add no support. `min_coverage` filters
    raw results. `rank_withheld_reason` explains missing ranks. Selection needs a stable
    tail or central class over the likely range of unresolved dosages and known weights
    for the full model.
    Supplied reference is provisionally fixed.
    Inspect `selection_eligible`, `selection_excluded_reason` and `ranked_excluded`
    (ranked scores blocked from selection before grouping or paging). Read `caveats`
    including range warnings, estimated_coverage, unknown_filter, homref_sensitive
    and reference_distribution_outdated, plus `validation` and `next`.
    Parameters default to none unless stated. `topics` (string or list from
    `genome://prs/topics` or `list_vocabulary`), `score_id`, `trait` (EFO ID or label),
    `population` (EUR/EAS/AFR/SAS/AMR panel), `min_coverage` 0.0,
    `order_by` 'percentile_then_coverage' (default), 'coverage_desc' or 'trait',
    `limit` 25 (clamped 1-100) + `offset` 0 (copy `continuation` from `more_results`),
    `best_per_trait` false (true keeps the best eligible score per trait).
    Unknown topics and invalid order give errors with choices. If a requested panel
    is absent, use the largest and mark `ancestry_flag`. A percentile ranks the
    `reference_population` and counts half of tied samples as below.""")
@tool_guard
async def polygenic_scores(topics: list[str] | str | None = None,
                           score_id: str | None = None, trait: str | None = None,
                           min_coverage: float = 0.0, population: str | None = None,
                           order_by: str = "percentile_then_coverage",
                           limit: int = 25, offset: int = 0,
                           best_per_trait: bool = False, *,
                           continuation: str | None = None) -> PrsOut | ErrorOut:
    """Return polygenic scores for the requested topics, score or trait."""
    return await prs_feature.polygenic_scores(
        topics, score_id, trait, min_coverage, population, order_by, limit, offset, best_per_trait)


@mcp.tool()
@tool_guard
async def genome_summary() -> GenomeSummaryOut | ErrorOut:
    """Use first when the user asks about their genome in general or you do not know
    what to look up. No parameters. An overview: stored variant-row counts and kinds
    (SNV/indel, het/hom, Ti/Tv, rows not matched to dbSNP), an inferred sex check beside
    the recorded sex, call quality, coverage, how much annotated material exists
    (SNPedia genotypes, polygenic score counts for ranked, withheld and ranked exclusions,
    literature, ancestry), a `frequency` section
    (how many variants are common, rare or not seen in the 1000 Genomes reference set),
    degradation `notes` and `next` calls to make.
    Cost: milliseconds when the variant statistics are precomputed and stored, about 20
    seconds when they are not and the scan runs live. Call it once, at the start.
    Failures: a source that is not built degrades to a null section plus a `notes` line
    rather than failing the tool. Local data only; limits are in the server
    instructions."""
    return await summary_feature.genome_summary()


@mcp.tool(
    description=f"""Use when the user asks what is interesting, surprising, good or
    notable about their genome and you don't know what to look up. Returns a deck
    with title, why, evidence grade, actionability,
    sensitivity and `next` calls. 1-4s by lens. Examples: discover();
    discover(lens='good_news'); discover(lens='polygenic_extremes', min_evidence='C').
    `lens` (default 'highlights'): highlights (all five sources), actionable
    (source-backed actions), surprising, good_news, risks, polygenic_extremes, fun
    (curated checkable traits with self_check). `min_evidence` (default 'D') keeps A-D at or
    above it. `population` EUR/EAS/AFR/SAS/AMR is inferred if omitted. Genotypes
    outside the LD map stay ungrouped with a note. `limit` (8 for highlights, else
    5, max 25) and `offset` 0 page. Copy `continuation` from `more_results`.
    PRS comparisons require a current panel, at least {MIN_SUPPORTED_PERCENT}% support
    and `selection_eligible` (stable rank class over the likely range of unresolved
    dosages with all weights known). `base_rate` counts eligible grouped traits before grade filtering.
    Check `notes` for withheld ranks and ranked exclusions. Use uncollapsed
    polygenic_scores() for `ranked_excluded`, `rank_withheld_reason` and
    `selection_excluded_reason`. Inference-only PGx can reach grade B and moderate
    confidence in highlights, with actionability none. Actionable excludes it.
    Use pharmacogenomics(gene=...) for VKORC1 and CYP4F2.
    `evidence.basis` starts claim-level: (claim grade), paper-type proxy: (a PROXY
    from cited paper types) or score-level:. A `low_confidence_call` weakens evidence.
    `clump_size` above 1 marks a shared signal. Actionability none means no
    source-backed action. See the server instructions for limits and do not re-rank.
    Invalid lens, grade or population errors list choices. Empty lenses explain why
    in `notes`.""")
@tool_guard
async def discover(lens: str = "highlights", min_evidence: str = "D",
                   population: str | None = None, limit: int | None = None,
                   offset: int = 0, *,
                   continuation: str | None = None) -> DiscoverOut | ErrorOut:
    """Return a deck of findings selected for the requested lens."""
    return await discovery.discover(lens, min_evidence, population, limit, offset)
