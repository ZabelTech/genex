# Architecture plan

**Goal** — a change to the MCP interface cannot change an offline score or
require a builder to load the server. Keep one Python application, SQLite,
the existing CLIs and both transports. Use the [shared rollout](engineering-roadmap.md)
for sequencing, verification and rollback.

## What to fix first

At [3ea682c](https://github.com/ZabelTech/genex/commit/3ea682c2bd320eaec36d55407b8de90c100b18fe),
[tools.py](../../mcp_server/tools.py) contains 207 top-level functions,
199 of them private. Importing any of the three builders below in a fresh
interpreter also loads `mcp_server.tools`, `mcp_server.app` and the MCP SDK.
The refresh path imports two more helpers inside `precompute_fresh`.
Moving the imports inside functions would leave this dependency in place.

| Consumer | Current dependency on tools.py | Proposed owner under mcp_server/ |
|---|---|---|
| [Panel distributions](../../build_prs_distributions.py) | Allele decoding, dosage, frequency SQL, scoring version | `genotypes.py`, `scoring.py`, `prs_store.py` |
| [Genome precompute](../../build_prs_precomputed.py) | Chromosome key, callable lookup, scoring, signature, frequency SQL | Existing `coverage.py`, `scoring.py`, `prs_store.py` |
| [Refresh](../../mcp_server/prs_refresh.py) and the score reader | Cached-row projection and signature | `prs_store.py` |
| [Genome summary builder](../../build_genome_summary.py) | Table detection and variant statistics | `sqlite_checks.py`, `variant_stats.py` |

These filenames describe proposed owners. Reuse an existing module where
it already owns the same operation. Keep the package initializer free of
registration. Builders and request handlers may import shared operations.
Those operations must have no path back to tool registration, FastAPI,
web workers or CLI entry points. Pass
connections and lookup functions explicitly. Keep ownership of transactions,
locks, request scope and background work with their existing callers.

## A0 · Record what must survive

- [ ] In a clean checkout capture the registered interface through
  [server.py](../../mcp_server/server.py) in a fresh process. Preserve the
  11 tool names, descriptions, input and output schemas, two resources,
  five resource templates and 13 prompts. Compare names, URIs and arguments,
  including defaults. Pair this with representative success, error, paging
  and truncation results. Use the same dependencies on both sides.
  Compare the stdio and mounted HTTP entry points in separate processes
  with fixed synthetic metadata. Exclude ephemeral session identifiers
  and request IDs from the comparison. Preserve list order and all public
  values, including error entities, pagination offsets and caveats.
- [ ] Add targeted import checks to unittest discovery. Inspect absolute,
  relative and function-local imports. Exercise each migrated builder in
  a fresh process and invoke the refresh predicate on a synthetic database.
  Block imports of the SDK package `mcp`, `mcp_server.app`, `mcp_server.server`,
  `mcp_server.tools` and `webapp` during that check. Shared modules under
  `mcp_server` must remain importable.
  Adopt each prohibition with the change that removes the dependency.
  Prove the check fails if a builder imports a moved helper through `tools`.
- [ ] Record the source-sensitive tests before moving definitions. In
  [check_mutations.py](../../tests/check_mutations.py), replace the
  `fn.__module__ == tools.__name__` arithmetic selection with an explicit
  set of the four PRS targets. Update qualified exception keys as functions
  move. Compare the operator and expression inventory by logical target.
  The original 65 trials include 61 detections and four reviewed equivalents.
  A total count can hide an operator swap. Fail if a moved target loses
  a comparison or multiplication, even when other targets gain one.

## A1 · Extract PRS computations and cache rules

- [ ] Move the SQLite table and column predicates to a leaf module first.
  The callable lookup uses the table predicate, so leaving it in the server
  would reintroduce the dependency through `coverage.py`. Keep the leaf free
  of imports from `config`, which already imports `coverage`. Verify tuple
  and named rows for table checks and named rows for column checks.
- [ ] Reuse `coverage.chrom_key` for PRS and finer ancestry. Move the callable
  lookup to `coverage.py`. Move the allele decoder and complement map to
  `genotypes.py`. Keep the frequency reader's treatment of nonstandard
  contig case separate. Preserve the distinct meanings of an absent track, a gap in a measured
  track, a filtered site and a failed genotype. Keep the existing clinical,
  PGx, ancestry and SNPedia rules separate.
- [ ] Move dosage, split-site resolution, model scoring and percentile
  calculation together. Keep the vectorized panel implementation. Compare
  it with the scalar path on the same multiallelic, missing and reference
  calls. Move catalog frequency SQL, the precompute signature, the shared
  projection and distribution freshness together. Let `scoring.py` own the
  shared scoring version. Let `prs_store.py` consume it and own the
  genome-only coverage version. Keep SQL and path resolution out of the
  arithmetic functions.
- [ ] Switch both builders, the public reader, the summary availability
  check, finer ancestry and refresh to the new owners. Give shared operations
  public names. Update tests where their consumers look up the symbol.
  Preserve the file identity checks, coverage revision recheck, schema
  rejection and transaction boundaries. Keep scoring v3 and coverage v1.

**Pass when** both PRS builders and the refresh predicate work with MCP imports
blocked. The independent worksheet must still produce 0.50 then 0.20 across
calculation, cache and public response. A changed catalog or coverage track
must invalidate the cache. A mismatched distribution must withhold the rank.
Hold any numerical change for separate review.

## A2 · Give summary statistics one implementation

- [ ] Reuse the A1 predicates. Extract variant aggregation, the PAR ranges,
  genotype SQL predicates, statistics version, folding and validation.
  Preserve the bounded row-count check and the frequency build stamp.
  Use the same implementation in the builder and live read. Keep read-only
  access in the request and all writes in the builder. Preserve the serialized
  statistics and version 3.
- [ ] Switch clinical interpretation, lineage and genome summary to the shared
  statistics and metadata reads. Leave response phrasing in the feature
  modules. Migrate the summary pause in [image_service.py](../../tests/image_service.py)
  to the lookup the summary actually calls. Pause immediately after
  reading A's metadata and before opening the next connection.

**Pass when** the third builder works without MCP imports, stored and live
results agree, stale frequency counts trigger the existing fallback, and a
paused summary cannot mix two published genomes. Confirm that the pause
is reached and that removing request pinning still fails the race test.

## A3 · Remove reverse imports before splitting the interface

- [ ] Give `tool_guard`, response capping and paging a single owner in
  `tool_guard.py`. Preserve decorator order, signatures, one genome scope,
  structured errors and one usage event per tool call. Keep the existing
  registration imports in `server.py`.
- [ ] Extract shared operations before the callers. Resolve these dependencies
  found by tracing function references across sections of `tools.py`.

  | Callers | Move first |
  |---|---|
  | Findings, literature, resources and vocabulary | PubMed access, retraction handling, keyword and FTS parsing. Keep shared text helpers independent of tool wrappers. |
  | Ancestry, findings and discovery | Resolved genotypes, plus-strand conversion, quality and frequency lookups. Keep `loci.py` independent of MCP. |
  | Summary, lineage and traits | Upload counts, coverage status, panel loading and genotype context. Keep lens assembly in discovery and preserve cache keys. |
  | PRS and discovery | Trait collapsing, grade and direction rules. Keep response hooks with the feature they decorate. |
  | Region resources and variant lookup | Coordinate normalization and liftover. Keep the existing missing-chain error. |

- [ ] Update clinical, PGx, lineage, finer ancestry, vocabulary and resources.
  Resolve the current two-way imports between tools and clinical, PGx and
  refresh. Include deferred imports in the check. Keep public resource calls
  through the guarded tool when they currently use it.

**Pass when** no feature imports a private name from `tools.py` and the
registration and response comparisons in A0 match under both entry points.
A nested or failed call must restore the previous genome selection.

## A4 · Move feature code one family at a time

- [ ] Move variant lookup, findings and genosets, literature, ancestry,
  polygenic scores, summary and discovery in that order. Before each move
  trace the helpers it calls. Move remaining shared dependencies first if
  the new feature would otherwise import an adapter. Each move includes
  its queries, interpretation, response construction and tests. Discovery
  consumes the other features' explicit operations. Avoid a new shared
  module containing unrelated helpers.
- [ ] Keep the seven original decorated functions in `tools.py` as thin
  adapters. Keep the other four tools in their existing modules. Preserve
  the [frozen retrieval evaluation](../../evals/semantic_retrieval_eval.py)
  by switching its private FTS import to the A3 owner. Update file and
  assertion anchors in [check_candidate.py](../../tests/check_candidate.py)
  with each move. Require all nine injected faults to trigger the designated
  assertions. Missing source edits and failures in setup invalidate a run.
- [ ] Remove each temporary private re-export once its last caller moves.
  Include direct imports, module attributes, string patch targets, mutation
  exceptions, resource handlers and offline evaluation scripts in the search.
  Update the [PRS specification](../implemented/prs-scoring.spec.md) and
  builder docstrings that still name the old helpers. Keep the pause
  pointing at the live consumer when the summary moves again.

**Finish when** all three builders run without loading MCP, the dependency
checks find no reverse paths, and `tools.py` contains only the seven public
adapters and imports. Run the [candidate checks](../../tests/README.md#candidate-checks).
Record the interface diff, fault detections and independent results on the
same revision. File length alone is insufficient evidence.
