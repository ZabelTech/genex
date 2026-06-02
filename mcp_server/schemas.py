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
class CitedPaper(BaseModel):
    pmid: str
    title: str | None = None
    abstract: str | None = None


class Finding(BaseModel):
    rsid: str
    gene: str | None = None
    chrom: str | None = None
    pos: int | None = None
    genotype: str
    magnitude: float | None = None
    repute: str | None = None
    summary: str | None = None
    # SNPedia-cited PMIDs for this rsID (evidence handles, mcp.spec.md §8): cite
    # these and retrieve the paper via search_literature / genome://literature/{pmid}.
    # The full list (for further research) even when `abstracts` below is capped.
    pmids: list[str] | None = None
    # Inline context, populated only when query_findings(detail=True) (mcp.spec.md §8):
    # the variant's SNPedia page wikitext, and the abstracts of its cited papers that
    # are in the local mirror (capped per finding; keyword-matching first).
    wikitext: str | None = None
    abstracts: list[CitedPaper] | None = None
    # LD clumping (mcp.spec.md §7.2): findings sharing a clump_id sit in one
    # LD block / locus and are NOT independent — their odds ratios must not be
    # multiplied. clump_size is that group's count. When clump=True the group's lead
    # carries clump_members (the suppressed rsIDs) + clump_note.
    clump_id: int | None = None
    clump_size: int = 1
    clump_members: list[str] | None = None
    clump_note: str | None = None


class FindingsOut(BaseModel):
    total_matches: int
    findings: list[Finding]
    clumped: bool = False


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


class SnpediaSearchOut(BaseModel):
    keyword: str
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


class LiteratureOut(BaseModel):
    query: str
    total_matches: int
    returned: int
    articles: list[Article]
