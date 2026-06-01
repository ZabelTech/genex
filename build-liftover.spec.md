# Spec: Build-aware position lookups + liftover

Status: **proposed.** Source: `improvements.spec.md` A-P1.
Touches `mcp_server/tools.py` (`query_variant`), `mcp_server/resources.py`,
`mcp_server/schemas.py`, `requirements.txt`, `ref/`.

## Motivation

Every coordinate in this server is **GRCh37**: the genome (`result.sqlite`), the
dbSNP cache (`ref/dbsnp_GRCh37_chr.vcf.gz`), and the derived `snpedia_loci` table
are all GRCh37, by design (mcp.spec.md §7.2; the `actn3` position join depends on
this single-build invariant). That keeps the *internal* joins correct.

The gap is **user-supplied coordinates.** `query_variant(chrom, pos)` and
`genome://region/{chrom}/{start}/{end}` silently assume GRCh37. A caller holding a
**GRCh38** coordinate (the build most external tools and SNPedia's own pages report
— SNPedia positions are GRCh38, mcp.spec.md §7.2) gets a wrong-position lookup that
returns `NotFound` or, worse, a *different* variant — with no signal that a build
mismatch happened. This bit the session during a position-level recheck.

## Current behavior (grounded)

`_query_variant` (`mcp_server/tools.py:142-149`) treats `(chrom, pos)` as GRCh37
and the error suggestion even says "genome build is GRCh37" — but there is no way
to *pass* a GRCh38 coordinate and have it work.

## Design

1. **Add an explicit `build` parameter** to `query_variant` and the `region`
   resource: `build: str = "GRCh37"` (accept `GRCh37`/`hg19`/`b37` and
   `GRCh38`/`hg38`/`b38` spellings, normalize). Default unchanged → no behavior
   change for existing callers.

2. **Liftover GRCh38 → GRCh37 before the lookup.** When `build` is GRCh38, lift the
   coordinate to GRCh37, then run the existing GRCh37 query. Use `pyliftover` with
   the UCSC chain file `ref/hg38ToHg19.over.chain.gz`:
   - lazy-load the chain (like the lazy SQLite accessors in `config.py`); cache the
     `LiftOver` object process-wide.
   - **Chain absent → structured error**, never a silent wrong-build lookup:
     `GenoscopeError(error_type=not_found, entity="liftover_chain",
     suggestion="place ref/hg38ToHg19.over.chain.gz")`.
   - **Unmappable position → structured error** (`message="chr…:… does not lift
     from GRCh38 to GRCh37"`), so the model knows the coordinate fell in a gap
     rather than that the variant is absent.

3. **Echo the build in the output.** Add `query_build` and `lifted_from` to
   `VariantOut` so a lifted lookup is self-documenting (`pos` is the GRCh37 site
   actually queried; `lifted_from` records the GRCh38 input).

4. **rsID path is unaffected** — rsIDs are build-independent identifiers; only the
   `(chrom, pos)` and `region` paths lift. SNPedia's GRCh38 positions are still
   avoided internally (we use dbSNP GRCh37 via `snpedia_loci`); this spec only adds
   a *user-facing* GRCh38 entry point.

## Schema / API changes

- `query_variant(..., build: str = "GRCh37")`; `region(..., build=...)`.
- `VariantOut`: add `query_build: str`, `lifted_from: str | None`
  (e.g. `"GRCh38 chr11:66095566"`).
- New dependency `pyliftover` in `requirements.txt`; chain file under `ref/`
  (gitignored like the other reference data — document the download in `setup.sh`).

## Files in play

- `mcp_server/tools.py` — `build` normalization + lazy liftover helper.
- `mcp_server/resources.py` — `region` build param.
- `mcp_server/schemas.py` — `VariantOut` build fields.
- `mcp_server/config.py` — lazy chain-file path + loader (mirrors the SQLite
  accessors).
- `requirements.txt`, `setup.sh`, `.gitignore` — `pyliftover`, chain download.
- `mcp.spec.md` §14 — document `LIFTOVER_CHAIN` env/path.

## Verification

- A known SNP queried by its **GRCh38** position with `build="GRCh38"` returns the
  same variant as querying its **rsID** (which resolves GRCh37 internally).
- Same position with default `build` (GRCh37) returns the *wrong* / no variant —
  proving the parameter is doing the work, not a coincidental match.
- Chain file removed → `build="GRCh38"` returns a structured `not_found` for the
  chain, not a wrong-build hit.
- Unmappable GRCh38 coordinate → structured "does not lift" error.

## Caveats / non-goals

- Liftover is **not** reversible at gap/inversion sites — surface unmappable
  coordinates loudly (Rule 11), don't approximate.
- No GRCh38 *genome* support — the genome stays GRCh37; this only translates
  inbound coordinates. A genuine GRCh38 genome would be a separate, larger change.
- pyliftover loads the whole chain in memory (~tens of MB) — acceptable, loaded
  lazily and only when a GRCh38 query arrives.
