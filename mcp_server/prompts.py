"""Local-only prompts (mcp.spec.md §10). The design doc's external-tool prompts
(cardiovascular_risk_report, drug_interaction_check, pathway_deep_dive) are out
of scope; these orchestrate only the v1 local tools."""

from __future__ import annotations

from .app import mcp


@mcp.prompt()
def genome_overview() -> str:
    """Summarise the user's most notable SNPedia-matched findings."""
    return (
        "Summarise this person's most notable genetic findings. Call "
        "query_findings(min_magnitude=3, order_by='magnitude_desc') for the "
        "high-magnitude SNPedia matches, group them by theme (cardiometabolic, "
        "neurological, pharmacogenomic, etc.), and for the most significant few "
        "call search_snpedia for context and search_literature for supporting "
        "papers. Make clear this is informational, not medical advice."
    )


@mcp.prompt()
def variant_briefing(rsid: str) -> str:
    """Brief the user on a single variant by rsID, using only local data."""
    return (
        f"Give a briefing on {rsid} for this person. Use query_variant(rsid='{rsid}') "
        f"for their genotype, query_findings(rsid='{rsid}') for the SNPedia "
        f"interpretation, search_snpedia(rsid='{rsid}') for the full write-up, and "
        f"search_literature for relevant papers. Informational only — not medical "
        f"advice."
    )
