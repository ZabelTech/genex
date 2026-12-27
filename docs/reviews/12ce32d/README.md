# Genex engineering review

**Decision for the hiring panel** · Advance to a senior backend systems interview. Hold the release. The strongest evidence is the way the author designed tests for interrupted writes and recovery. The weakest is the lack of a consistent answer to two questions that matter more than any individual computation. Whose genome is this answer about? What does the system say when the evidence conflicts?

[ZabelTech/genex comparison](https://github.com/ZabelTech/genex/compare/a1e56baf6e0fe09eb8121edb074f339ae5a982d9...12ce32d1d9d02051c576012bdd353cfd964ad151) · main `a1e56ba` to codex/genoscope-review-fixes `12ce32d` · 83 commits, 173 files, +23,982 / −8,179. The base is the merge base. Git lists one author on the branch, including merges. Commit counts cannot establish independent authorship, time spent, collaboration or individual judgment. No claim about the use of AI follows from branch names.

I assumed a senior backend hire for a single-operator service handling sensitive data. This is a risk-based review of the diff and relevant inherited behavior, with execution against the fixes tip. It is not a line-by-line certification of every file, a clinical validation or an audit of a live deployment. All new experiments used synthetic inputs. References below point to the reviewed revision.

## What warrants an interview

- **Recovery is treated as part of correctness.** Main selected by file modification time. The branch stages parsing, requires a pending marker, publishes after mandatory processing and pins a path per tool call. A failed parse, cache write or interrupted upload is much less likely to become the active result. Tests pause real code at the metadata read, kill a container and verify the surviving job. See [webapp.py:178](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L178), [webapp.py:293](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L293), [mcp_server/config.py:82](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/config.py#L82) and [tests/image_service.py:73](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/tests/image_service.py#L73).
- **The PRS writer has thoughtful safeguards.** The sidecar lock has a stable inode. SQLite handles recovery. Before publication the writer rechecks file identity, catalog signature and coverage revision under a write transaction. Changing coverage invalidates cached scores. See [mcp_server/prs_lock.py:12](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/prs_lock.py#L12), [build_prs_precomputed.py:152](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/build_prs_precomputed.py#L152) and [build_callable_regions.py:196](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/build_callable_regions.py#L196). This is stronger evidence of systems ability than the number of endpoints.
- **Tests challenge the implementation.** The reviewed inventory detects silent skips. Fault trials check the intended assertion. The evidence suite contains independently sourced records and arithmetic checks. The limits are documented. The HG002 interval contains 24 source records on one chromosome. It supports a narrow claim about ingest fidelity. Extrapolating to clinical accuracy or population calibration would be unwarranted.
- **The refactor pays down real coupling.** The main tool module shrank from 5,635 lines to 219. Seven adapters share request scope, pagination, errors and usage recording. Genotype decoding and PRS arithmetic now have identifiable owners. The remaining duplication in biological decisions matters more than module length.

## Release blockers

### 1 · An open client can attribute a result to the wrong subject

**High · Reproduced at the initialization and tool boundaries · Inherited, only partly addressed.** [mcp_server/app.py:82](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/app.py#L82) and [mcp_server/app.py:118](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/app.py#L118) put the person's details into instructions when a client initializes. [mcp_server/tool_guard.py:31](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/tool_guard.py#L31) and [mcp_server/config.py:74](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/config.py#L74) select afresh on the next call. I initialized with Alpha, whose test genotype was 0/1. After publishing Beta, the next lookup returned Beta's 1/1. The original instructions still named Alpha. I tested the functions used by the session, without assuming any particular client's display behavior.

Even a single operator can replace a sample. A previously started explanation or a paginated query can silently span subjects. Bind a nonidentifying publication ID to the session, require a fresh initialization when it changes and remove mutable demographics from persistent instructions. Pin page continuation to the same ID. Test two calls and two pages over one connected session, publishing B between them. The second call must stay on A or explicitly stop.

### 2 · Damage to the active result silently reactivates an older one

**High · Reproduced · New selection policy.** [mcp_server/config.py:24](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/config.py#L24), [mcp_server/config.py:65](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/config.py#L65) and [webapp.py:1027](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L1027) rank only databases whose marker is readable. After publishing Alpha and Beta, I replaced Beta's synthetic file with invalid bytes. Both the UI selector and MCP returned Alpha. A readable marker with a broken variants schema already fails safely. Losing the marker itself defeats that protection. [tests/test_review_ingest.py:243](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/tests/test_review_ingest.py#L243) covers the former. A malformed never-published file is a different case.

Keep the last successful publication ID outside the result in a durable, atomically updated registry. Commit the result before advancing the pointer. On restart, fail closed if the referenced database cannot be verified. Leave previous jobs explicitly accessible. Add corruption, missing-file, interrupted-pointer-update and deliberate-rollback tests. This also avoids opening one database per retained job on every new request.

### 3 · Reordering catalog placements changes a genotype answer

**High · Reproduced · Inherited first-match behavior remains in the rewritten fallback.** [mcp_server/variant_lookup.py:78](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/variant_lookup.py#L78) and [mcp_server/coverage.py:67](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/coverage.py#L67). For an rsID absent from the sample, I supplied two valid placements, one callable and one uncovered. Reversing the catalog rows changed the answer from `homozygous_reference` to `no_coverage`. An incompatible observed allele at one location plus an empty callable second location also produced a reference answer. The helper receives candidate sites without a stable ordering or a rule for conflicting placements.

Require one defensible normalized placement before inferring a reference call. Otherwise report unresolved placement and invite an explicit coordinate. Sorting alone would only make an arbitrary answer repeatable. Test every permutation, aliases, occupied sites, filtered calls and disjoint intervals. Preserve valid multi-record raw lookups.

### 4 · Trait inference and catalog matching disagree about contradictory evidence

**High · Reproduced in the reducers · Inherited trait logic alongside stricter new catalog handling.** [mcp_server/genome_context.py:123](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/genome_context.py#L123) drops all reference pairs if any nonreference pair exists. [mcp_server/loci.py:53](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/loci.py#L53) distinguishes an unused alternative from a contradiction on the same allele. With equally supported G>T rows of 0/0 and 0/1, the trait path chose G/T and the catalog path withheld the call. The special case for split siblings is valid for a different unused ALT. It cannot explain this example.

Share a decision about conflicting observations before applying feature-specific grading. Test same-ALT conflict, different unused ALT, genuinely duplicated observations, placeholders and permutations in traits, findings, lineage and scoring. Each consumer may present uncertainty differently. None should silently turn a contradiction into an observed genotype.

## Other findings in priority order

### 5 · SQLite downloads can omit committed data

**High · Reproduced under WAL · Inherited export path, relevant to new recovery claims.** [webapp.py:1102](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L1102) validates status then returns the live file. The startup refresh at [webapp.py:803](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L803) can update that file. With WAL enabled and the writer open, a committed table was visible through SQLite and absent from the bytes served by the download path. The default writer need not use WAL for the underlying problem to matter. A raw file stream also lacks a consistent read transaction during concurrent updates. I did not reproduce corruption in rollback-journal mode.

Serve a temporary SQLite backup or an immutable published export. Check its publication ID and integrity, then remove it on completion or cancellation. Cover WAL, a concurrent refresh, range requests and cleanup. Budget disk space for large snapshots.

### 6 · Reference selection in preflight differs from the annotation command

**High for additional reference configurations · Static · Inherited.** [webapp.py:111](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L111) and [webapp.py:625](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L625) check a build and chromosome style derived from the upload. [webapp.py:642](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L642) invokes the shell with the input alone. [annotate_vcf.sh:20](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/annotate_vcf.sh#L20) and [annotate_vcf.sh:93](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/annotate_vcf.sh#L93) default to GRCh37 with chr prefixes and check build mismatch. Having a matching GRCh38 or unprefixed cache can pass the first check while the worker still targets different files. The script can reject a mismatch. I did not observe a wrong-build annotation. The documented Fly setup seeds only GRCh37/chr.

Explicitly constrain the accepted input to the supported reference bundle before queueing work, or pass validated reference paths throughout and verify downstream assembly compatibility. Exercise each accepted build/style with real tiny reference files. For direct GENOME_DB mode verify assembly metadata before coordinate interpretation.

### 7 · Failed optional outputs can appear as finished downloads

**Medium · Reproduced · Inherited.** [webapp.py:249](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L249), [webapp.py:527](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L527) and [webapp.py:1001](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L1001) check file existence after overall success. With a failed PMID step and a partial TSV, the status response advertised the TSV. [pmid_metadata.py:327](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/pmid_metadata.py#L327) commits batches, so an interrupted database can be structurally readable and incomplete. Recovery forgets phase outcomes. The archive path at [webapp.py:458](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L458) already demonstrates staging and atomic rename.

Persist a completion manifest or publish each optional artifact only when complete. Separate resumable working data from public data. Test failure after the first batch and again after restart. A failed enrichment should leave the core upload usable.

### 8 · A malformed summary cache can produce a plausible wrong count

**Medium · Reproduced · Inherited and moved.** [mcp_server/variant_stats.py:178](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/variant_stats.py#L178) checks version, top-level count and frequency stamp, then only verifies that chroms is a list. A one-row genome with a version-3 cache, row_count 1 and empty chroms returned zero variants. [mcp_server/genome_summary.py:162](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/genome_summary.py#L162) only adds a metadata mismatch note when both totals exist. Normal builders produce a complete payload. This is a damaged-cache case.

Validate count types, nonnegative totals, per-contig consistency and the sum of rows before accepting cached data. Use the existing live fallback on failure. Include malformed nested objects and impossible subgroup counts.

### 9 · Failure before worker entry can strand a job indefinitely

**Medium · Reproduced · Inherited boundary.** [webapp.py:582](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L582) enters keep_awake before the exception handler at [webapp.py:767](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L767). With keep-awake enabled and an invalid interval, conversion failed and the job remained queued. [webapp.py:990](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L990) discards the future. Cleanup at [webapp.py:1069](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L1069) will refuse a busy registry. Thread startup failure is another path to this state.

Validate a positive finite interval at startup. Record a terminal state at the outermost worker boundary and observe future exceptions. Test invalid configuration and a failed thread launch, then call cleanup.

### 10 · Coordinate validation does not match the public contract

**Medium · Reproduced · Inherited.** [mcp_server/variant_lookup.py:16](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/variant_lookup.py#L16) checks presence but omits bounds. A position of 10 to the power of 20 raised OverflowError outside the structured tool guard. [mcp_server/resources.py:85](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/resources.py#L85) also converts region bounds without checking the genomic range or original ordering. The variant interface accepts both ID and coordinate, with liftover occurring before the ID branch.

Validate one lookup form, positive bounds and interval order before liftover or SQL. Return the same typed input error through tools and resources. Keep valid reversed-strand mappings distinct from reversed user input.

### 11 · Data handling defaults deserve an explicit deployment decision

**High before wider deployment · Static · Inherited owner choices.** [mcp_server/config.py:306](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/config.py#L306) defaults to a one-year bearer token and describes the lack of selective early revocation. [mcp_server/usage.py:67](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/mcp_server/usage.py#L67) retains argument values by default. [webapp.py:539](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/webapp.py#L539) and [rsid_to_pmid.py:168](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/rsid_to_pmid.py#L168) can send sample-derived rsIDs to NCBI when both local indexes are absent. This is a conditional data flow, not evidence that a particular deployment sent data. A local mapping still permits downstream PMID requests.

Prefer short access lifetimes, a documented revocation procedure, metadata-only telemetry and a local-only setting that refuses remote enrichment unless authorized. Make the data flow visible at upload. Test missing indexes with an outbound-call recorder. Verify deployed settings before drawing conclusions about actual exposure.

### 12 · Migration and rollback need a release rehearsal

**High operational impact · Documented breaking change.** Main has no published_ns marker. The branch intentionally ignores unmarked jobs. [DEPLOY.md:373](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/DEPLOY.md#L373) calls for reprocessing and preserving source files. A successful code deployment can therefore leave a previously working installation with no automatically selected result. Explicit GENOME_DB bypasses automatic ranking and is a separate operator contract.

Inventory existing jobs, original inputs, space and compatible catalogs before rollout. Reprocess a copy, compare subject identity and counts, verify downloads and only then switch. Keep a tested rollback target. Avoid starting old mtime-based code against a mixed directory containing pending jobs.

### 13 · Release checks leave two distinct gaps

**Medium · Static.** [.github/workflows/tests.yml:30](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/.github/workflows/tests.yml#L30) runs the full candidate gates on main pushes. The PR job provides less evidence before merge. [.github/workflows/deploy.yml:16](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/.github/workflows/deploy.yml#L16) correctly uses the successful push SHA, but a successful rerun of an older main commit can still satisfy that condition. Concurrency orders running jobs, not commit ancestry. [tests/test_release.py:52](https://github.com/ZabelTech/genex/blob/12ce32d1d9d02051c576012bdd353cfd964ad151/tests/test_release.py#L52) exercises trigger filtering without a stale successful rerun.

Run image and interruption checks before merging relevant changes. Compare the candidate with the current main tip immediately before a normal deployment. Make intentional rollback explicit. Promote a tested image digest if exact binary identity matters. Fly currently rebuilds from source and the Python base and OS packages can move.

## Verification and limits

- Python 3.12.14, bcftools, samtools and htslib 1.21. Installed constrained runtime and development requirements. pip check, configured Ruff, mypy and git diff --check passed. Ruff selects four rules on a file list. Mypy reported 27 files, excluding webapp, discovery and findings as direct targets.
- Required runner, default order, seed 37. **1,863 unit and integration cases plus 9 upload cases passed with zero skips.** Combined line and branch coverage was 87.15%. It covered 14,542 of 16,469 statements and 5,047 of 6,008 branches. Discovery measured 99% combined, scoring 98%, rsid_to_pmid 51% and pmc_fulltext 0%. The runner used its Python network guard. I did not reproduce the CI operating-system network namespace for the host tests.
- All 9 deliberate faults were caught. Across nine selected functions, 61 of 65 generated mutations were detected. Four survivors have documented equivalence rationales. This is targeted evidence. The frozen retrieval evaluation matched all 14 expected results across four queries.
- Docker passed interrupted publication, restart, recovery and broken-schema scenarios, with 40 matching runtime package versions. The initial unmodified build could not verify the GitHub certificate. I used a build-only mount for the host CA bundle and a standard 022 umask after restrictive workspace permissions prevented the non-root import. No repository changes. These were local scenario tests, not the exact Fly artifact.
- Five alternating runs per revision with 10,000 synthetic variants and two CPUs. The bundled baseline is **7dda8ac**, already on the fixes branch, so these numbers say nothing definitive about main. Median upload time went from 3.071 to 2.026 seconds, median lookup from 1.284 to 1.159 ms and peak single-process RSS from 90,088 to 83,176 KiB. Concurrent checks and a small fixture make the deltas directional. I did not run the four-million-variant trial, shuffled suite, full production catalogs or live Fly deployment.
- Reproduction script uses the branch's disposable ingest fixture. It calls actual selection, tool and download code, injects catalog placements and tests individual reducers. Run from the checkout with the constrained test environment active using `PYTHONPATH=. python docs/reviews/12ce32d/genex_probes.py`. See the [probe script](genex_probes.py) and [observed output](observations.txt). It performs no live service requests.

## Hiring assessment

**Senior backend candidate** · Advance. The author shows good instincts about SQLite, failure injection, deterministic fixtures and operational recovery. A code sample cannot establish independent ownership or how someone reviews another engineer's design. I would require a live change before making an offer.

**Staff engineer or first engineering lead** · Insufficient evidence. A review of this size combines migration, domain changes, mass extraction, CI policy and release behavior. I would ask for a staged rollout with named invariants, measurable rollback conditions and a smaller review sequence. A credible split would land characterization tests, publication and migration, domain corrections, mechanical extraction, then release automation. Discovery still has 1,843 lines and findings 1,143. Split by decisions that change independently, starting with conflicting evidence. Avoid a rewrite.

**Independent clinical ownership** · Require qualified domain review and broader external benchmarks. The checked-in evidence tests narrow implementation claims. They cannot establish clinical sensitivity, ancestry transferability or appropriate use in patient decisions.

### A 60-minute interview that would change the decision

1. **15 minutes on identity.** Draw the lifecycle from initialize through two tool calls, publication, corruption and rollback. Look for an external active pointer, durable ordering, explicit failure and a strategy for old sessions.
2. **25 minutes pairing.** Give the candidate the order-dependent rsID example. Ask them to add a failing permutation test and implement the smallest safe change. Look for abstention under ambiguity, preservation of raw observations and a check of other consumers. A solution that only sorts the rows fails this exercise.
3. **10 minutes on operations.** Ask how to export a live SQLite database while a refresh writes to it. Expect discussion of backups, transaction boundaries, disk pressure and cleanup.
4. **10 minutes on leadership.** Ask which parts they would ship first and which data leaves the machine. Look for a defensible trade-off, a rollback rehearsal and willingness to narrow unsupported scientific claims.

I would support a senior hire if the candidate identifies the identity risk without prompting and produces a regression test that fails for the right reason. I would withhold independent production ownership if they rely on test counts or dismiss conflicting observations as impossible.
