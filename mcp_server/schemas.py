"""Pydantic output models. Annotating a tool's return type with these makes
FastMCP emit an `outputSchema` and populate `structuredContent` (mcp.spec.md §6).
Each tool returns its success model or `ErrorOut`, so the declared return type is
a union and the structured error payload (§7/§13) is preserved."""

from __future__ import annotations

from pydantic import BaseModel


class ErrorOut(BaseModel):
    error: bool = True
    error_type: str
    message: str
    entity: str | None = None
    suggestion: str | None = None


# ─── query_variant ────────────────────────────────────────────────────────
class VariantOut(BaseModel):
    chrom: str
    pos: int
    rsid: str | None = None
    ref: str
    alt: str
    gt: str | None = None
    gq: int | None = None
    dp: int | None = None
    qual: float | None = None
    filter: str | None = None


class VariantsOut(BaseModel):
    total_matches: int
    variants: list[VariantOut]
    # Coverage disambiguation (mcp.spec.md §7.2): "variant" when matches are
    # present; on a no-variant lookup the callable_regions track resolves it to
    # "homozygous_reference" (callable, matches the reference) or "no_coverage" (the
    # site wasn't reliably sequenced — we don't know). Absent track / uncovered site
    # stays a not_found error, never a fabricated negative.
    status: str = "variant"
    region_mean_dp: float | None = None
    # Build provenance (mcp.spec.md §8): query_build echoes the requested
    # build; lifted_from records the original GRCh38 coordinate when a GRCh38 query
    # was lifted to the genome's GRCh37 before lookup (else null).
    query_build: str = "GRCh37"
    lifted_from: str | None = None


# ─── query_findings ───────────────────────────────────────────────────────
class Finding(BaseModel):
    """A generic finding (mcp.spec.md §8). `type` discriminates the source:
      - "snpedia": a genotype you carry that SNPedia annotates. id=rsid;
        summary=genotype blurb; content=the SNPedia page wikitext; pmids=papers the
        page cites; magnitude/repute populated.
      - "pmid": a paper (cited by a variant you carry) whose title/abstract matched
        the keyword. id=PMID; summary=paper title; content=the abstract; pmids=papers
        THIS paper cites (its reference list — deferred, null for now);
        year/journal/pub_types carry the evidence signal; magnitude/repute null."""
    type: str                          # "snpedia" | "pmid"
    id: str                            # rsid (snpedia) | PMID (pmid)

    summary: str | None = None         # genotype blurb | paper title
    content: str | None = None         # full SNPedia wikitext | full abstract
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

    # Paper evidence metadata (type=pmid only; null for snpedia).
    year: int | None = None
    journal: str | None = None
    pub_types: list[str] | None = None
    # Intrinsic evidence strength from <PublicationType> (1..4; 4 = meta-analysis/
    # systematic review, 1 = no qualifying signal). A returned field the model
    # weighs — NOT a hidden multiplier (evidence-tier.spec.md §3). None when the
    # build hasn't run (column absent) — graceful degradation, no fabricated tier.
    evidence_tier: int | None = None

    # LD clumping (mcp.spec.md §7.2; snpedia findings only — odds ratios that share a
    # clump_id are correlated and must not be multiplied). clump=True collapses each
    # clump to its lead, which carries clump_members + clump_note.
    clump_id: int | None = None
    clump_size: int = 1
    clump_members: list[str] | None = None
    clump_note: str | None = None


class FindingsOut(BaseModel):
    total_matches: int
    findings: list[Finding]
    clumped: bool = False
    # Retracted pmid findings dropped by the default filter (0 shown explicitly —
    # never a silent drop; evidence-tier.spec.md §3). include_retracted=True keeps
    # them and leaves this 0.
    retracted_excluded: int = 0


# ─── search_snpedia (two branches) ─────────────────────────────────────────
class SnpediaPageOut(BaseModel):
    rsid: str
    content: str
    scraped_at: str | None = None
    pmids: list[str] | None = None
    attribution: str


class SnpediaMatch(BaseModel):
    rsid: str
    excerpt: str
    # BM25 relevance score (rsid > title > body) when the keyword search runs over
    # the FTS index; null in the LIKE fallback. More negative = more relevant.
    score: float | None = None


class SnpediaSearchOut(BaseModel):
    keyword: str
    total_matches: int = 0
    matches: list[SnpediaMatch]
    attribution: str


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
    # None when the build hasn't populated the column (graceful degradation).
    evidence_tier: int | None = None


class LiteratureOut(BaseModel):
    query: str
    total_matches: int
    returned: int
    articles: list[Article]
    # Retracted papers dropped by the default filter (0 shown explicitly — never a
    # silent drop; evidence-tier.spec.md §3). include_retracted=True keeps them.
    retracted_excluded: int = 0
