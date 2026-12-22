"""Pydantic output models. Annotating a tool's return type with these makes
FastMCP emit an `outputSchema` and populate `structuredContent` (mcp.spec.md §6).
Each tool returns its success model or `ErrorOut`, so the declared return type is
a union and the structured error payload (§7/§13) is preserved."""

from __future__ import annotations

from typing import ClassVar, Literal

from pydantic import BaseModel, Field, PrivateAttr

from .score_stability import SelectionBlock
from .scoring import MIN_SUPPORTED_PERCENT, RankBlock


class ErrorOut(BaseModel):
    error: bool = True
    error_type: str
    message: str
    entity: str | None = None
    suggestion: str | None = None


class Capped(BaseModel):
    """Base for list-shaped responses that the tool edge may shrink to fit the
    response-size cap (response-size-limit spec). A subclass declares its sheddable
    list (`LIST_FIELD`) and, if it has a per-page count to keep in sync, `COUNT_FIELD`
    (`total_matches` always stays the true full count and is never touched). When a
    response is over budget, `Page.fit` or the unpaged `cap()` drops trailing items;
    `truncated`/`truncation` surface that so it's never a silent drop (Rule 11).

    `_cap_exempt` marks an exact by-id result (e.g. search_literature(pmid=...)) the
    caller explicitly asked for in full — the guard skips capping it entirely."""

    truncated: bool = False
    truncation: str | None = None
    # Set by the tool edge when the response is one page of a longer list: how many
    # matches were not returned and the exact call for the next page. None when the
    # response holds every match (or the tool does not page).
    more_results: str | None = Field(
        default=None,
        description="Set when this response is one page of a longer list: how many "
                    "matches were not returned and the exact call for the next page.")

    LIST_FIELD: ClassVar[str | None] = None
    COUNT_FIELD: ClassVar[str | None] = None
    _cap_exempt: bool = PrivateAttr(False)
    _page_order: bytes = PrivateAttr(default=b"")

    def page_hook(self, call: str) -> None:
        """Adjust tool-specific fields for a page with more results."""

    def cap(self, budget: int, offset: int = 0) -> object | None:
        """Shed trailing items from the declared list until the serialized JSON is
        ≤ `budget`. Returns None when it fits — leaving the model trimmed with
        `truncated`/`truncation` set, the note naming the resume offset (`offset` +
        kept) so a re-query continues with no overlap or gap. Returns the first list
        item when even a single item overflows — an irreducible result the caller
        hard-errors on instead, pointing at that item's by-id retrieval. The note is
        measured as part of each candidate (it costs budget too), so the kept prefix
        fits *with* the marker. Mutates the model in place."""
        field = type(self).LIST_FIELD
        if field is None:
            return None
        full = list(getattr(self, field))
        n = len(full)
        count_field = type(self).COUNT_FIELD

        def measure(k: int) -> int:
            setattr(self, field, full[:k])
            if count_field:
                setattr(self, count_field, k)
            self.truncated = True
            self.truncation = (
                f"response capped at {budget} chars: returned the first {k} of "
                f"{getattr(self, 'total_matches', n)} match(es); "
                f"continue from offset={offset + k}")
            return len(self.model_dump_json())

        self.truncated, self.truncation = False, None
        if len(self.model_dump_json()) <= budget:
            return None  # fits at full size (caller normally checks first)
        # largest prefix length in [0, n] that fits *with its marker* — monotonic.
        lo, hi, best = 0, n, 0
        while lo <= hi:
            mid = (lo + hi) // 2
            if measure(mid) <= budget:
                best, lo = mid, mid + 1
            else:
                hi = mid - 1
        if best == 0 and n > 0:
            self.truncated, self.truncation = False, None  # hard-error; model discarded
            return full[0]  # first item alone overflows -> caller hard-errors
        measure(best)  # leave the model at the best-fitting prefix, marker set
        return None


# ─── query_variant ────────────────────────────────────────────────────────
class FrequencyOut(BaseModel):
    """1000 Genomes phase 3 allele frequency of a stored variant, or why there is none.
    All eight keys are always present; unused ones are null."""
    status: str                     # seen|not_seen|no_reference|not_in_genome|not_built
    af: float | None = None
    ac: int | None = None
    an: int | None = None
    band: str | None = None         # common|low_frequency|rare|very_rare (by global af)
    populations: dict[str, float] | None = None   # AFR/AMR/EAS/EUR/SAS, non-null only
    source: str | None = None
    note: str | None = None


class VariantOut(BaseModel):
    chrom: str
    pos: int
    rsid: str | None = None
    submitted_id: str | None = Field(default=None, description="Submitted identifier, unverified.")
    rsid_status: Literal["matched", "unmatched", "unverified"] = "unverified"
    rsid_source: str | None = None
    rsid_bundle: str | None = None
    ref: str
    alt: str
    gt: str | None = None
    gq: int | None = None
    dp: int | None = None
    qual: float | None = None
    filter: str | None = None
    frequency: FrequencyOut | None = None


class VariantsOut(Capped):
    LIST_FIELD: ClassVar[str | None] = "variants"  # response-size-limit spec
    total_matches: int
    variants: list[VariantOut]
    # Coverage disambiguation (mcp.spec.md §7.2): "variant" when matches are
    # present; on a no-variant lookup the callable_regions track resolves it to
    # "homozygous_reference" (callable, matches the reference) or "no_coverage" (the
    # site wasn't reliably sequenced). "filtered" and "estimated_coverage" also
    # leave the genotype unresolved, as does "deleted" (a called deletion from upstream
    # covers the site). An uncovered site stays a not_found error.
    status: str = "variant"
    region_mean_dp: float | None = None
    # Build provenance (mcp.spec.md §8): query_build echoes the requested
    # build; lifted_from records the original GRCh38 coordinate when a GRCh38 query
    # was lifted to the genome's GRCh37 before lookup (else null).
    query_build: str = "GRCh37"
    lifted_from: str | None = None
    # Follow-up calls (summary-hooks spec 2.1): at most three, only for sources present.
    next: list[str] = []


# ─── query_findings ───────────────────────────────────────────────────────
class CallQuality(BaseModel):        # genotype insights and snpedia findings
    dp: int | None = None
    gq: int | None = None
    filter: str | None = None
    low_confidence: bool


class Finding(BaseModel):
    """A generic finding (mcp.spec.md §8). `type` discriminates the source:
      - "snpedia": a genotype you carry that SNPedia annotates. id=rsid;
        summary=genotype blurb; content=the SNPedia page prose as plain text; pmids=papers the
        page cites; magnitude/repute populated.
      - "pmid": a paper (cited by a variant you carry) whose title/abstract matched
        the keyword. id=PMID; summary=paper title; content=the abstract; pmids=papers
        THIS paper cites (its reference list — deferred, null for now);
        year/journal/pub_types carry the evidence signal; magnitude/repute null."""
    type: str                          # "snpedia" | "pmid"
    id: str                            # rsid (snpedia) | PMID (pmid)

    summary: str | None = None         # genotype blurb | paper title
    content: str | None = None         # plain-text SNPedia page prose | full abstract
    pmids: list[str] | None = None     # papers cited BY this source

    # Linked variant context (optional; the carried variant this finding is about).
    variant_id: str | None = None      # the variant's rsid (== id for snpedia)
    gene: str | None = None
    chrom: str | None = None
    pos: int | None = None
    genotype: str | None = None

    # SNPedia effect-size scoring (type=snpedia only; null for pmid).
    magnitude: float | None = None
    repute: str | None = None

    # Ancestry-matched frequency (ancestry-frequencies.spec; snpedia findings, only
    # when a `population` is supplied/inferred). population_geno_freq = how common the
    # user's genotype is in that superpopulation (0..1); frequency_flag warns when the
    # genotype is rare/absent there, i.e. a European-derived odds ratio may not transfer.
    population: str | None = None          # the superpopulation these refer to
    population_geno_freq: float | None = None
    rarity_phrase: str | None = None       # plain-words rarity of population_geno_freq (> 0)
    frequency_flag: str | None = None      # "rare_in_population" | "absent_in_population"

    # Paper evidence metadata (type=pmid only; null for snpedia).
    year: int | None = None
    journal: str | None = None
    pub_types: list[str] | None = None
    # Intrinsic evidence strength from <PublicationType> (1..4; 4 = meta-analysis/
    # systematic review, 1 = no qualifying signal). A returned field the model
    # weighs — NOT a hidden multiplier (evidence-tier.spec.md §3). None if unknown.
    evidence_tier: int | None = None
    evidence_label: str | None = None      # plain-words label of evidence_tier
    # type='pmid' only: whether the corpus marks the cited paper retracted. Carried for
    # the same reason as Article.retracted -- since 2026-12-14 these are returned rather
    # than dropped, so the label must come with them. None if unknown.
    retracted: bool | None = None

    # LD clumping (mcp.spec.md §7.2; snpedia findings only — odds ratios that share a
    # clump_id are correlated and must not be multiplied). clump=True collapses each
    # clump to its lead, which carries clump_members + clump_note.
    clump_id: int | None = None
    clump_size: int = 1
    clump_members: list[str] | None = None
    clump_note: str | None = None

    # Call confidence of the matched genome row (snpedia findings only; null for pmid and
    # genoset). Same model and thresholds as discover's `Insight.call`.
    call: CallQuality | None = None

    def by_id_hint(self) -> str | None:
        """The by-id retrieval call for this finding, named in the hard-error
        suggestion when a single finding's content overflows the response cap
        (response-size-limit spec)."""
        if self.type == "snpedia":
            return f"query_findings(rsid={self.id!r})"
        if self.type == "pmid":
            return f"search_literature(pmid={self.id!r})"
        return None


class FindingsOut(Capped):
    LIST_FIELD: ClassVar[str | None] = "findings"  # response-size-limit spec
    total_matches: int
    findings: list[Finding]
    clumped: bool = False
    # Retracted pmid findings dropped by the default filter (0 shown explicitly —
    # never a silent drop; evidence-tier.spec.md §3). include_retracted=True keeps
    # them and leaves this 0.
    retracted_excluded: int = 0
    # In-band nudge on a zero-result keyword search: the corpus indexes formal MeSH
    # vocabulary, so a lay term may need reformulating (see mesh-entry-expansion.spec).
    suggestion: str | None = None
    next: list[str] = []


# ─── infer_ancestry (ancestry-frequencies.spec) ─────────────────────────────
class AncestryOut(BaseModel):
    """Approximate, superpopulation-level ancestry from the genome, inferred by naive
    Bayes over SNPedia's HapMap population-genotype frequencies. `superpopulation` is
    the most likely of AFR/AMR/EAS/EUR/SAS (None when too few markers); `confidence`
    is its posterior; `posteriors` are all five. Markers are LD-correlated, so the
    confidence is overstated — report it as approximate, never a hard label."""
    superpopulation: str | None
    confidence: float
    runner_up: str | None = None
    markers_used: int
    posteriors: dict[str, float] = {}
    note: str | None = None
    next: list[str] = []


# ─── search_literature ─────────────────────────────────────────────────────
class Article(BaseModel):
    pmid: str
    title: str | None = None
    journal: str | None = None
    year: int | None = None
    authors: list[str]
    doi: str | None = None
    pmcid: str | None = None
    has_fulltext: bool
    abstract: str | None = None
    # Relevance ranking (relevance-ranking spec). `score` is the BM25 relevance
    # (title weighted above abstract) from the keyword search — null for an exact
    # PMID fetch or in the LIKE fallback; more negative = more relevant.
    score: float | None = None
    # Intrinsic evidence strength from <PublicationType> (1..4; see Finding).
    # None when this paper has no recorded tier.
    evidence_tier: int | None = None
    evidence_label: str | None = None
    # Whether the corpus marks this paper retracted. Since `include_retracted` defaults
    # to true (owner decision 2026-12-14) a retracted paper is returned rather than
    # dropped, so the label has to travel with it: `retracted_excluded` goes to 0
    # exactly when they are included, and an unmarked retraction would be served with a
    # title, an abstract and an `evidence_tier` saying how strong the evidence is.
    # None when the status of this paper is unknown.
    retracted: bool | None = None

    def by_id_hint(self) -> str:
        """The by-id retrieval call for this article, named in the hard-error
        suggestion when a single abstract overflows the response cap."""
        return f"search_literature(pmid={self.pmid!r})"


class LiteratureOut(Capped):
    LIST_FIELD: ClassVar[str | None] = "articles"  # response-size-limit spec
    COUNT_FIELD: ClassVar[str | None] = "returned"
    query: str
    total_matches: int
    returned: int
    articles: list[Article]
    # Retracted papers dropped by the default filter (0 shown explicitly — never a
    # silent drop; evidence-tier.spec.md §3). include_retracted=True keeps them.
    retracted_excluded: int = 0
    # In-band nudge on a zero-result query: reformulate a lay term to formal MeSH
    # vocabulary and retry (see mesh-entry-expansion.spec). Without any cached full
    # text it names that cause instead, because no wording could match.
    suggestion: str | None = None
    next: list[str] = []


# ─── polygenic_scores ([[prs-scoring]]) ─────────────────────────────────────
class PrsHeadline(BaseModel):
    """One PGS Catalog evaluation picked as the representative. The metric label is the
    Catalog's own, verbatim; values are not comparable across scores (many are
    covariate-adjusted, OR/HR/Beta carry no unit)."""
    metric: str | None = None
    estimate: float | None = None
    ci_lower: float | None = None
    ci_upper: float | None = None
    n: int | None = None
    ancestry: str | None = None
    external: bool = False
    pmid: str | None = None


class PrsValidation(BaseModel):
    """Published evaluations of a score (PGS Catalog performance metadata)."""
    evaluations: int
    external_evaluations: int
    ancestries: list[str]
    matches_population: bool | None = None   # null when the person's population is unknown
    headline: PrsHeadline | None = None
    note: str


class PrsEvidence(BaseModel):
    """The first five counts partition mapped sites. Only observed calls and
    references inferred from supplied callable intervals support a rank.
    Estimated depth marks a subset of unsupported sites. Filtered, uncovered
    and unresolved split sites are subsets of the imputed or unusable terms.
    Unusable sites include those that the reference panel cannot score. They
    count for neither side. Unknown filter status marks observed sites where the direct database
    lacks FILTER metadata.
    """
    observed: int
    supplied_reference: int
    assumed: int
    imputed: int
    unusable: int
    estimated: int
    filtered: int
    no_coverage: int
    unresolved_split: int
    unknown_filter: int  # observed sites missing FILTER metadata in a direct database


RankWithheldReason = RankBlock | Literal["no_reference_distribution", "reference_distribution_outdated"]


class RiskFactor(BaseModel):
    __doc__ = f"""One published score. The raw sum includes assumed and imputed terms.
    Coverage divides observed plus supplied-reference sites by the published
    count, before rounding. A percentile needs {MIN_SUPPORTED_PERCENT}% support and a current panel.
    A rank alone does not qualify a score for selection. Selection needs a stable
    tail or central class over the likely range of unresolved dosages and known
    weights for the full model. Supplied reference dosages are provisionally fixed. Inspect
    selection_excluded_reason separately from rank_withheld_reason.
    """
    _possible_grade: str | None = PrivateAttr(default=None)
    _assured_grade: str | None = PrivateAttr(default=None)
    _direction_disputed: bool = PrivateAttr(default=False)
    score_id: str
    trait_reported: str | None = None
    trait_efo: str | None = None
    topics: list[str] = []
    weight_type: str | None = None
    raw_score: float
    variants_used: int
    variants_mapped: int
    variants_total: int | None
    coverage: float | None
    evidence: PrsEvidence
    rank_withheld_reason: RankWithheldReason | None = None
    selection_eligible: bool = False
    selection_excluded_reason: SelectionBlock | None = None
    percentile: float | None = None
    reference_population: str | None = None
    ancestry_flag: str | None = None   # "reference_population_mismatch" when applicable
    caveats: list[str] = []            # "low_coverage", "no_reference_distribution",
    # "estimated_coverage" (interpolated depth), "palindromic", or "homref_sensitive"
    # (an extreme percentile that may reflect assumed reference genotypes when
    # coverage is absent or estimated), or
    # "platform_sensitive" (an extreme percentile on a score whose effect allele is the
    # reference allele at >=95% of sites: effectively an ALT-allele count, sensitive to
    # calling differences between the user's platform and the low-coverage reference
    # panel — treat as uncertain; the percentile itself is not altered), or
    # "reference_distribution_outdated" (prs.db's distributions were built by older
    # scoring code; the percentile is withheld until they are rebuilt), or (only when the
    # PGS Catalog performance data is built) "no_published_evaluation" /
    # "not_evaluated_in_population" (the person's superpopulation was never evaluated).
    # Every token here is registered in trait_rules.PRS_CAVEAT_CAP with the grade cap its
    # meaning justifies: at most C where the published evidence is weak or this genome's
    # reading of the score is unreliable, no cap for "palindromic", and D for those that
    # leave no percentile at all. A token NOT in that table is graded D, fail closed —
    # that net is for a caveat from data or from unclassified code, never for one this
    # server writes.
    validation: PrsValidation | None = None   # null when performance data is not built
    # best_per_trait=True only: how many other scores share this score's trait key
    other_scores_for_trait: int | None = None


class PrsOut(Capped):
    _revision: str | None = PrivateAttr(default=None)
    LIST_FIELD: ClassVar[str | None] = "factors"  # response-size-limit spec
    total_matches: int
    disputed_traits: int = 0
    ranked_excluded: int = 0  # full matching set, before collapse or paging
    factors: list[RiskFactor]
    next: list[str] = []
    notes: list[str] = []


# ─── genome_summary (summary-hooks spec) ────────────────────────────────────
class SummarySubject(BaseModel):
    name: str | None = None
    sex: str | None = None
    age: str | None = None
    line: str                       # deterministic: present parts joined by ", "


class VariantCounts(BaseModel):
    total: int                      # stored rows (includes 0/0 rows), not a carried-variant count
    snv: int                        # ref and alt both a single base in {A,C,G,T}, case-insensitive
    indel_other: int                # every other row (indels, MNPs, symbolic alleles, '*', '.', N)
    heterozygous: int               # gt in 0/1, 1/0, 0|1, 1|0
    homozygous_alt: int             # gt in 1/1, 1|1
    hom_ref_rows: int               # gt in 0/0, 0|0 (stored rows that are neither het nor hom-alt)
    other_gt: int                   # total - heterozygous - homozygous_alt - hom_ref_rows
    haploid: int                    # single-allele gt (subset of other_gt)
    transitions: int
    transversions: int
    ti_tv: float | None             # transitions / transversions over SNVs; null if 0 tv; round(x, 3)
    autosomes: int
    chr_x: int
    chr_y: int
    chr_m: int
    other_contigs: int
    no_rsid: int                    # rsid null or '' or '.'
    no_rsid_note: str


class SexCheck(BaseModel):
    recorded: str | None            # meta subject_sex as stored
    inferred: str | None            # "male" | "female" | "undetermined"; null if no X data
    x_het_ratio: float | None       # round(x, 3)
    y_calls: int                    # non-PAR chrY rows
    x_haploid_calls: int            # non-PAR chrX single-allele rows
    consistent: bool | None
    note: str


class CallQualityStats(BaseModel):
    mean_dp: float | None
    mean_gq: float | None
    rows_with_dp: int
    rows_with_gq: int


class CoverageSummary(BaseModel):
    available: bool                 # callable_regions present
    callable_bases: int | None = None
    low_or_no_coverage_bases: int | None = None
    fraction_callable: float | None = None
    note: str


class SnpediaCounts(BaseModel):
    genotypes_carried: int
    good: int
    bad: int
    other_repute: int
    magnitude_ge_1: int
    genosets_firing: int | None     # null when genoset tables absent


class AncestrySummary(BaseModel):
    superpopulation: str | None
    confidence: float | None
    markers_used: int


class AnnotationSummary(BaseModel):
    snpedia: SnpediaCounts | None
    polygenic_scores_evaluated: int | None
    polygenic_scores_withheld: int | None
    polygenic_scores_ranked_excluded: int | None = None
    polygenic_scores_disputed_traits: int | None = None
    literature_articles: int | None
    ancestry: AncestrySummary | None


class BandCounts(BaseModel):
    common: int                     # af >= 5%
    low_frequency: int              # 1% <= af < 5%
    rare: int                       # 0.1% <= af < 1%
    very_rare: int                  # af < 0.1%, including AC=0 records
    not_seen: int                   # contig covered by the reference set, no record
    no_reference: int               # contig not covered (chrM, decoys)
    ac_zero: int                    # subset of very_rare listed with AC=0 (global view only)


class FrequencyBands(BaseModel):
    snv: BandCounts
    indel_other: BandCounts


class FrequencyPopulation(BaseModel):
    superpopulation: str
    confidence: float | None
    bands: FrequencyBands


class FrequencySummary(BaseModel):
    source: str
    samples: int
    built_at: str | None
    wording: str                    # how to say "not seen" (never "novel")
    rows: int                       # equals variants.total
    overall: FrequencyBands
    population: FrequencyPopulation | None
    notes: list[str] = []           # the indel caveat


class GenomeSummaryOut(BaseModel):
    subject: SummarySubject | None
    genome_build: str = "GRCh37"
    variants: VariantCounts
    sex_check: SexCheck
    call_quality: CallQualityStats
    coverage: CoverageSummary
    annotation: AnnotationSummary
    frequency: FrequencySummary | None = None   # null when allele frequencies are not built
    notes: list[str] = []           # every degradation (Rule 11)
    next: list[str] = []


# ─── discover (insight-discover spec) ───────────────────────────────────────
class Rarity(BaseModel):
    population: str                  # EUR/EAS/AFR/SAS/AMR
    genotype_freq: float | None      # 0..1; null for PRS
    phrase: str                      # deterministic rarity phrase


class GwasStatement(BaseModel):
    """One replicated GWAS Catalog association for an rsID a SNPedia insight is about
    (claim-evidence spec §1-§2). It is a SEPARATE statement beside the insight's own
    grade: `grade` is always "B" and says nothing about the SNPedia summary it sits
    next to. The mirror stores only pairs with >= 2 distinct publications at p < 5e-8,
    at least one of them not a UK-Biobank-only report; "distinct publications" counts
    reports, not independent samples (consortium re-analyses share cohorts). The
    reported risk allele and the direction of effect are deliberately not used, so this
    never says which of the person's alleles raises anything."""
    trait: str                  # EFO/MONDO label from the mirror
    efo_id: str                 # bare ontology id, e.g. MONDO_0005148
    publications: int           # distinct PMIDs at p < 5e-8 (>= 2)
    best_p: str                 # the P-VALUE text of the most significant row, e.g. "7E-45"
    grade: str                  # always "B" — a replicated association, never A
    basis: str                  # begins "claim-level: GWAS Catalog ..."
    release: str                # YYYY-MM-DD of the catalog release the mirror was built from


class Evidence(BaseModel):
    grade: str | None                # "A".."D"; null only when tier data is unavailable
    basis: str                       # exactly what the grade rests on
    pmids: list[str] = []            # non-retracted cited PMIDs present in the local corpus;
                                     # lens "fun": curated PMIDs kept whether or not in the corpus,
                                     # only corpus-marked-retracted ones removed
    # Replicated GWAS Catalog associations for this insight's rsID (SNPedia genotype
    # insights only; empty for genosets, curated panel entries, polygenic scores,
    # pharmacogene insights, and whenever data/gwas.db is not built). Each is its own
    # claim-level statement and never changes `grade`, `basis`, `why` or the ranking.
    associations: list[GwasStatement] = []


class Insight(BaseModel):
    id: str                          # rsid | gsNNN | PGS score id | gene symbol
    kind: str                        # "genotype" | "genoset" | "polygenic_score" | "trait"
                                     # | "pharmacogene"
    source: str                      # "snpedia" | "pgs_catalog" | "curated_panel" | "cpic"
    title: str
    why: str                         # deterministic one-liner: why this surfaced
    gene: str | None = None
    genotype: str | None = None      # SNPedia "(A;G)" form; null for genoset/PRS
    direction: str | None = None     # "good" | "bad" | "unknown"; null for PRS
    magnitude: float | None = None   # SNPedia magnitude
    percentile: float | None = None  # PRS
    raw_score: float | None = None   # PRS
    rarity: Rarity | None = None
    evidence: Evidence
    # Whether a source this server reads defines something to do about the item
    # (claim-evidence spec §4.1). Required, so no construction site can forget it.
    #   "prescribing" — a pharmacogene insight: CPIC has prescribing guidance
    #     for a listed drug.
    #   "lifestyle" — one of the three curated panel entries whose outcome is about a
    #     daily choice (lactase persistence, the two alcohol-flush variants).
    #   "none" — NO SOURCE-BACKED ACTION, which is not the same as "nothing can be done":
    #     SNPedia, the PGS Catalog and the GWAS Catalog carry no action data at all, so a
    #     real lifestyle lever (say an HFE or MTHFR claim) also reads as "none" here.
    actionability: str
    # How heavy the item is, as a LABEL a caller can sort, filter or phrase on (spec
    # §4.2). No lens drops an item on it: D49 removed the `highlights` hold-back,
    # so the default deck shows what its sources find and this field is how a caller
    # tells a heavy item from a light one. One of
    # "light" (a curated panel or lineage item), "health" (the default), "serious" (an
    # ACMG SF or other high-stakes gene, rs429358, or a keyword in the title, the SNPedia
    # summary or an attached GWAS trait). Required.
    #
    # It is a gene-list-and-keyword guess and MISCLASSIFIES in three known ways:
    #   - false positives: a protective or neutral finding that merely mentions "cancer"
    #     is `serious`;
    #   - false negatives: a condition phrased without a listed keyword or gene
    #     ("neurodegenerative", "haemochromatosis", "coronary artery disease") stays
    #     `health`. Keywords match as case-insensitive SUBSTRINGS (claim-evidence D21),
    #     so compounds ARE caught -- "lung adenocarcinoma", "glioma", "cystic fibrosis
    #     carrier" -- with a short exception list for "tumour/tumor necrosis factor";
    #   - a SNPedia insight whose attached GWAS statement names a keyword trait is
    #     `serious` even when the SNPedia sentence is not about that trait (a pigmentation
    #     variant whose GWAS traits include a carcinoma), so a light finding can carry a
    #     heavy label. Nothing is hidden by it; it only reads conservatively.
    # Because the GWAS trait text exists only once data/gwas.db is built, the same insight
    # can be `health` without the mirror and `serious` with it.
    sensitivity: str
    call: CallQuality | None = None  # null for genoset and PRS (not assessed)
    caveats: list[str] = []
    clump_size: int = 1
    next: list[str] = []             # drill-down calls, as strings
    outcome: str | None = None       # lens "fun": the sentence for the user's genotype class
    self_check: str | None = None    # lens "fun": a question the user can answer from their own life
    category: str | None = None      # lens "fun": panel category

    def by_id_hint(self) -> str | None:
        return self.next[0] if self.next else None


class BaseRate(BaseModel):           # polygenic_extremes only
    traits_evaluated: int
    traits_in_tails: int
    expected_in_tails: float
    tail_percent: float
    statement: str


class DiscoverOut(Capped):
    _revision: str | None = PrivateAttr(default=None)
    LIST_FIELD: ClassVar[str | None] = "insights"
    total_matches: int               # eligible insights after clumping/collapse, before paging
    lens: str
    population: str | None           # population actually used for rarity / PRS reference
    population_source: str | None    # "caller" | "inferred" | None
    min_evidence: str
    withheld_below_evidence: int     # lens-eligible but graded below min_evidence
    insights: list[Insight]
    base_rate: BaseRate | None = None
    notes: list[str] = []            # degradations and shortfall explanations (Rule 11)
    # Follow-up calls for the response as a whole (not the per-insight `next`): only
    # lens 'actionable' carries one, `clinical_variants()`, unconditionally (D3). Every
    # other lens, 'highlights' included, leaves this empty. Not the LIST_FIELD, so
    # capping never sheds it.
    next: list[str] = []

    def page_hook(self, call: str) -> None:
        if not any(i.kind == "polygenic_score" for i in self.insights):
            self.base_rate = None

    def cap(self, budget: int, offset: int = 0) -> object | None:
        """Shed trailing insights like the base class, then drop `base_rate` if no
        polygenic insight survived (claim-evidence D30). `base_rate` exists to be read
        AGAINST the extreme percentiles on the page; left behind alone it is a statement
        about scores the response no longer shows."""
        out = super().cap(budget, offset)
        if not any(i.kind == "polygenic_score" for i in self.insights):
            self.base_rate = None
        return out
