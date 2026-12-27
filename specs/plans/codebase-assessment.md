# Genoscope codebase assessment

**Overall rating — 7.5/10** · 17 December 2026

I would give Genoscope **8.5/10 for its intended use as a single-user genomics
research platform** and **7/10 against the engineering standards of a
professionally maintained commercial product**. These are engineering judgments.
The overall rating reflects the consequences of errors, especially when handling
genomic evidence and access to personal data.

This assessment covers [`65cca69`](https://github.com/ZabelTech/genex/commit/65cca690317c224d21e44f91cec74ed6a999698d)
on `codex/genoscope-review-fixes`. The local and remote snapshots matched.
All 1,725 discovered tests and nine standalone upload checks passed locally.
[GitHub CI passed](https://github.com/ZabelTech/genex/actions/runs/49993867331)
for the same commit. The subsequent [test quality plan](test-quality.plan.md)
sets out how to take the test suite from 9/10 to 10/10.

## Scorecard

| Category | Rating | Assessment |
|---|---:|---|
| Functional correctness | 8.5/10 | Conservative handling of contradictory and missing evidence |
| Test quality | 9/10 | Excellent regression coverage of meaningful failure scenarios |
| Domain modelling | 8.5/10 | Careful representation of genomic uncertainty |
| Data integrity | 8.5/10 | Strong publication consistency and cache invalidation |
| Architecture | 6.5/10 | Domain logic and MCP interfaces are tightly coupled |
| Maintainability | 6.5/10 | Oversized modules and private dependencies across modules |
| Security | 5/10 | Deliberately permissive authentication defaults |
| Performance engineering | 8/10 | Sensible precomputation, indexing and caching |
| Operational maturity | 7/10 | Good CI and deployment safeguards, limited recovery automation |
| Scientific validation | 7/10 | Strong internal consistency, limited independent validation |
| Technical debt | 7.5/10 | Removing legacy upload support reduced the number of paths to maintain |

## Strengths

### Handling uncertainty

Genoscope distinguishes missing coverage, conflicting genotypes, unavailable
population frequencies and insufficient ancestry evidence. These distinctions
change the answers a user receives.

- A clearly superior call can resolve contradictory genotypes. Ambiguous calls
  remain undetermined regardless of row order.
- A missing population frequency remains unknown, even when a global rate exists.
- A missing LD map leaves findings ungrouped and produces a warning.
- Maternal lineage requires weighted marker support. Contradictory coverage
  limits confidence.
- A qualifying multi-variant rule can appear in a whole-genome search even
  when no single variant passes the same magnitude filter.

### Test engineering

The reviewed snapshot contained about 26,800 lines of Python at the repository
root and in `mcp_server/`, including offline builders, and 30,500 lines in
`tests/`. The strongest evidence of quality is the set of failure modes those
tests exercise.

- [Ingestion and publication tests][ingest] run real `bcftools` normalization,
  import the result into SQLite and verify clinical and pharmacogenomic calls
  for a multi-allelic indel. They also cover interrupted uploads, subprocess
  termination and publication of a new genome during an active query.
- [Polygenic risk score tests][prs] check that a same-size catalog replacement
  invalidates cached scores.
- [MCP response tests][api] check that pagination resumes after the last result
  actually returned when a response hits its size limit.

### Pragmatic infrastructure

SQLite, immutable genome publication and precomputed scores suit the
single-user workload. The [deployment workflow][deploy] checks out the exact
commit that passed CI on `main`. I would preserve this simplicity.

## What limits the rating

### Architecture and coupling

[`mcp_server/tools.py`][tools] contains 5,692 lines, about 21% of the application
Python counted above. It combines MCP interfaces, SQL queries, genotype
interpretation, polygenic risk scoring, statistical calculations, discovery
ranking and response formatting.

Even the [offline PRS builder][builder] imports private functions such as
`_score_models` and `_build_callable_lookup` from the MCP module. Changes to
one interface can therefore affect offline builds. This is the biggest
structural weakness.

I would extract scoring and genotype interpretation behind shared application
services while preserving the existing MCP signatures and regression tests.

```mermaid
flowchart TD
    A[MCP server] --> D[Application services]
    B[Web application] --> D
    C[Offline builders] --> D
    D --> E[Genomic domain logic]
    D --> F[Data access]
    F --> G[SQLite]
```

### Security defaults

Two deliberate configuration decisions materially lower the score. This
assessment covers the [repository defaults][config]. I did not audit the live
deployment or its environment overrides.

| Setting | At the reviewed commit |
|---|---|
| Self-hosted access token lifetime | 365 days by default, configurable via `GENOSCOPE_AS_ACCESS_TTL` |
| Individual access token revocation | Unavailable. Rotating the signing key invalidates every client. |
| OAuth client metadata host restrictions | Disabled |

A comment in the [Fly configuration][fly] still describes a one-hour token lifetime.
I would reconcile the documentation, shorten the token lifetime and enforce the
client metadata host policy. The long exposure window matters for credentials
that grant access to a genome. See [RFC 6750, section 5.3](https://www.rfc-editor.org/rfc/rfc6750.html#section-5.3)
for guidance on limiting bearer token lifetimes.

### Independent scientific validation

The suite provides strong evidence that the implementation follows its
specifications. To assess the scientific accuracy of those specifications, I
would extend the existing [ancestry study][study] with a broader validation
programme across the product.

- Curate independent reference genomes with known genotypes and callable regions.
- Compare results with established external tools and published benchmarks.
- Report accuracy, concordance, exclusions and undetermined calls across releases.

Passing the engineering checks alone cannot establish clinical validity.

## Recommended next steps

These are rough engineering estimates from the review.

| Priority | Improvement | Estimated effort |
|---|---|---:|
| P0 | Harden authentication defaults | 0.5–1 day |
| P1 | Extract genomic domain logic from MCP | 3–5 days |
| P1 | Establish independent reference benchmarks | 3–7 days |
| P2 | Introduce stricter type checking and linting | 1–3 days |
| P2 | Automate deployment smoke tests and recovery checks | 2–3 days |
| P3 | Establish performance regression benchmarks | 1–2 days |

## Principal engineer's verdict

As a portfolio project, Genoscope demonstrates substantial engineering ability
across data pipelines, domain modelling, statistical computation, AI integration
and defensive programming. Its strongest signal is the depth of consideration
given to failure modes and ambiguous evidence. Its weakest is architectural
discipline as the project has grown.

I would use it for personal genomic research. I would want another engineering
and validation phase before offering it commercially to strangers. With focused
architectural improvements, security hardening and independent validation,
**9/10 overall is achievable without a rewrite**.

[ingest]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/tests/test_review_ingest.py
[prs]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/tests/test_review_prs.py
[api]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/tests/test_api_upgrades.py
[deploy]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/.github/workflows/deploy.yml
[tools]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/mcp_server/tools.py
[builder]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/build_prs_precomputed.py
[config]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/mcp_server/config.py
[fly]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/fly.toml
[study]: https://github.com/ZabelTech/genex/blob/65cca690317c224d21e44f91cec74ed6a999698d/finer_ancestry_study.py
