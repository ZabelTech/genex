"""genoscope-mcp — read-only MCP server over the personal genome (local data).

v1 ships four local-only tools (query_variant, query_findings, search_snpedia,
search_literature) + genome:// resources, mounted into the existing FastAPI
webapp. See mcp.spec.md. External-API tools are out of scope (§17 of the spec).
"""

__version__ = "1.0.0"
