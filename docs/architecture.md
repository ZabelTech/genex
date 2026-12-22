# Genoscope architecture

One FastAPI process serves the upload UI and the Streamable HTTP MCP
endpoint. Stdio exposes the same MCP tools. The upload worker stages a
job under `uploads/<job_id>/`, checks local references, normalizes and
annotates the VCF, and builds the SQLite result.

```mermaid
flowchart TD
    Browser["Browser form submits one VCF"] --> Upload["Upload API accepts one VCF and optional BED"]
    Upload --> Admission["Reserve intake capacity before reading multipart data"]
    Admission --> Worker["Worker validates, annotates and builds SQLite"]
    Worker --> Outcomes["Record allele frequency and genome summary outcomes"]
    Outcomes --> Literature["Literature enrichment uses local indexes and per-upload permissions"]
    Literature --> Ready["Commit and verify job completion"]
    Ready --> Registry["Atomically activate the verified job in .active.json"]
    Registry --> Session["MCP initialize pins the selection generation"]
    Direct["GENOME_DB override"] --> Session
    Session --> Read["Genome reads use pinned inputs and local catalogs"]
    Read --> Client["Tool and resource responses go to the MCP client"]
    Ready --> Export["Download by job ID verifies eligible artifacts"]
    Export --> DownloadFiles["Annotated VCF and verified literature files go to the requester"]
    Export --> Backup["SQLite export verifies a standalone backup"]
    Backup --> Download["Snapshot and strong ETag go to the requester"]
```

The publication registry is the source of truth for upload selection.
`/current` reports [upload progress](../mcp_server/publication.py#L477)
separately. A rejected retry preserves the prior progress bookmark.
A completed job can remain downloadable after a different job takes over.
The SQLite export takes a read-transaction backup that includes committed
WAL pages and verifies the copy before sending it. Optional literature output needs
proof in `meta.literature_v1`. Copying files can invalidate that proof.
[Publication and downloads](../specs/userbackend.spec.md#8-download-endpoints)

## Where decisions live

- [Service ownership](../mcp_server/prs_lock.py#L57) covers the stable
  uploads directory before recovery. Cooperating CLI writers need the
  same fence. The explicit live switch still takes the registry lock.
  [Admission](../mcp_server/admission.py#L114) reserves space and inodes
  before [multipart parsing](../upload_jobs.py#L413). It bounds upload,
  refresh and export work separately and counts retained jobs on disk.
  The [input budget](../mcp_server/admission.py#L195) charges both spooled
  files and reserves room for control files before the job is created.
  The [status projection](../upload_jobs.py#L234) shows optional steps
  separately and reports unknown when completion evidence cannot be verified.
- `webapp.py` coordinates uploads. `mcp_server/publication.py` verifies and
  activates results. `mcp_server/artifacts.py` checks literature completion
  and `sqlite_export.py` prepares downloadable snapshots.
- `mcp_server/config.py` resolves sources for sessions and requests.
  [Session contract](../specs/mcp.spec.md#session-lifetime-and-switching-genomes)
- `mcp_server/variant_lookup.py` retrieves raw rows. `mcp_server/genotypes.py`,
  `mcp_server/loci.py` and `mcp_server/coverage.py` resolve observations,
  placements and coverage for interpretation.
- `mcp_server/findings.py` and `mcp_server/discovery.py` coordinate queries
  and assemble responses. `mcp_server/finding_evidence.py` owns SNPedia
  annotation membership, citations, PMID matching, retractions and the
  minimum evidence grade. `mcp_server/discovery_ranking.py` chooses clump
  leads and owns the PRS, pharmacogenomics and panel keys and deck ordering.
  Evidence and ranking changes can be checked with `tests.test_discover`,
  `tests.test_review_evidence`, `tests.test_import_boundaries` and
  `tests.test_claim_evidence_review`. [Contributor test guide](../tests/README.md)

### Decision map

The [focused checks](../tests/README.md#focused-checks) reproduce the cases
below from synthetic inputs. Follow the [upgrade procedure](../DEPLOY.md#deploying-the-current-upload-format)
when the deployment has existing genomes or caches.

| Decision and owner | Public contract and smallest failure | Compatibility and upgrade impact |
| --- | --- | --- |
| Assembly · [`publication.require_storage_build`](../mcp_server/publication.py#L66) validates stored coordinates for direct reads, selection, export and migration. [Upload normalization](../annotate_vcf.sh#L181) separately checks REF against the selected FASTA. | Storage needs one nonempty GRCh37 build value (including accepted aliases). Trying to adopt a marked job with only `meta.build=GRCh38` leaves the previous selection in place. A single PASS row with a mismatched REF fails the upload before activation. [Upload build contract](../specs/userbackend.spec.md#5-build--chr-style-detection--dbsnp-preflight) | A GRCh38 coordinate query can still lift to GRCh37 with the configured chain. Reprocess compatible originals for missing or incompatible storage metadata or an unverified reference. Preserve the previous image and volume for rollback. |
| Coverage · [`parse_line`](../build_callable_regions.py#L75) checks supplied intervals before replacement. [`coverage.verified_track`](../mcp_server/coverage.py#L232) checks stored evidence when opening a genome. | Explicit callable with numeric depth zero fails import. Depth-only zero supplies no coverage. Status-only callable and positive supplied depths remain valid. Changing a guarded interval invalidates the track. Lost rows or tables with surviving evidence block selection and export. [Recovery tests](../tests/README.md#coverage-recovery) | Isolate affected and unknown jobs and previous exports. Check the backup against its independent manifest. Re-ingest verified originals for incomplete tracks. A successful rescore of a verified legacy track installs the [row change checks](../mcp_server/coverage.py#L80) and rebuilds the v5 coverage cache. Keep quarantined jobs out of old readers during [rollback](../DEPLOY.md#1-freeze-and-inventory). |
| Upload form · [draft and selection handlers](../templates/index.html#L291) bind subject fields and permissions to the submitted file and check the active job after cleanup. | Selecting a second file clears inherited details. Cancellation sends no request. A partial failure can leave files behind after selection has already cleared. [UI contract](../specs/userinterface.spec.md) | Verify selection and status before showing readiness. Ignore late replies from a previous view. [Single-tab exercise](../tests/README.md#single-tab-upload-and-cleanup) |
| IDs · [`variant_identity.catalog_bundle`](../mcp_server/variant_identity.py#L44) gates catalog ID use by all readers. Ingest passes trusted annotator output through [`identifiers`](../mcp_server/variant_identity.py#L33). | The annotator clears input IDs before normalized allele matching. A submitted `rs1801133` on an unmatched `chr3:6 T>G` can appear in coordinate provenance but cannot create an rsID hit, match count, catalog join or literature request. [Download provenance](../specs/userbackend.spec.md#identifier-provenance-in-annotated-downloads) | Legacy IDs without verified provenance are exposed only as submitted IDs. Reprocess from originals. Rebuild summaries and regenerate job-local literature outputs on the replacement upload. |
| Score eligibility · [`scoring.MIN_SUPPORTED_PERCENT`](../mcp_server/scoring.py#L304) sets the cutoff used by [`scoring.rank_eligibility`](../mcp_server/scoring.py#L335) for scores, discovery, best-per-trait selection and summary counts. | Observed calls plus references supported by supplied callable intervals must cover at least 90% of the published site count before rounding. For 100 published sites and 98 mapped, 89 supported withholds the rank and 90 clears the support gate. A low `min_coverage` can show the raw sum, evidence counts and `rank_withheld_reason`. [Score contract](../specs/implemented/prs-scoring.spec.md#design) | Estimated coverage, assumed sites and imputation contribute no support. A cutoff-only change reuses current caches because the gate runs on read. Changes to computed genome evidence require a coverage version bump and new precompute. Changes to shared panel arithmetic require a scoring version bump and regenerated distributions. |
| Score selection · [`score_stability`](../mcp_server/score_stability.py#L8) defines the tail cutoff and [tests completions](../mcp_server/score_stability.py#L124). | Raw rank can survive exclusion. Unresolved dosage that can move a score between classes disqualifies it before trait grouping. Inconclusive bounds also withhold selection. Within each trait, [choose the winner](../mcp_server/trait_rules.py#L78) by grade, exact support fraction and then score ID. [Signed controls](../specs/plans/evidence-policy.md#predicted-synthetic-controls) | Keep the distinction between withheld and ranked but excluded in summaries and discovery. Check both tails, instability, stale caches and paging after a change. |
| PGx provenance · [`SiteCounts`](../mcp_server/pgx_evidence.py#L8) checks support for both decks and [explains supplied references](../mcp_server/pgx_evidence.py#L44). | `sites_measured` counts direct calls. Supplied references retain explicit, depth-derived or unknown origin. An inference-only card cannot authorize a prescribing action. [PGx policy](../specs/plans/evidence-policy.md#3-pgx-counts-caps-and-discovery) | Refresh schemas and clients for required origin and supplied-reference fields. Keep an ambiguous legacy origin unknown. Wider claims need [independent evidence](../specs/plans/evidence-evaluation.md). |
| Paging · [`pagination.Page`](../mcp_server/pagination.py#L38) checks the query and source state in `bind`, the result revision and order in `_order`, and the final source state in `check_sources`. | Replay the entire call from `more_results`. Rebuilding identical PRS rows can change the refresh revision while leaving the total unchanged. The old call returns `invalid_continuation`. After a subject change it returns `reconnect_required`. Global catalog pages keep bare offsets. [Continuation contract](../specs/mcp.spec.md#continuing-a-list) | Discard earlier pages and start at offset zero after invalidation. After a subject change, initialize a new session first. Never carry continuations across upgrades or rollback. |
| Host guidance · [`app.HOST_GUIDANCE` and `MEDICATION_GUIDANCE`](../mcp_server/app.py#L23) supply shared language to initialization and prompts. | An answer to a medication question attributes published guidance to the applicable phenotype and citation, keeps observations distinct from assumptions, and recommends qualified confirmation for health or medication decisions. A prompt-only client must receive the policy too. [O14 decision](../specs/original-feel/decisions.md#L156) | Refresh cached connector instructions and prompts on upgrade. The host controls its generated answers. Under [O15](../specs/original-feel/decisions.md#L169) default to no search and withhold support for unverified clients. Check synthetic outbound arguments separately. |

The [`polygenic_scores`](../mcp_server/tools.py#L145) and
[`discover`](../mcp_server/tools.py#L203) descriptions and
the [`RiskFactor` schema description](../mcp_server/schemas.py#L362) use
`MIN_SUPPORTED_PERCENT` when the server builds its tool registration.

[Releases](../DEPLOY.md#releasing) start by hand once the tests of `main` have passed.
Public health reports liveness. [Private readiness](../webapp.py#L1197)
requires an authenticated local request. The operator must compare the
intended selection and a known result on the isolated instance.
[Offline validation](../tests/check_release.py) binds the retained image,
two rollback sources and scored trials to separately held receipts.

## Troubleshooting

**Unavailable selection.** Check `GET /current` for `selection_state` and
`active_job_id`. If a job is still pending or failed, check
`GET /status/<job_id>` and the job's `run.log`. For a busy database, check for
an active writer and retry after it completes. For a populated volume
requiring migration or repair, preserve the registry and its marker and
verify the intended job from trusted records before taking recovery action.
With `GENOME_DB` set, check the override path, schema and build metadata.
[Upgrade and recovery procedure](../DEPLOY.md#deploying-the-current-upload-format)

**Stale session.** A switch, clear, rollback or replacement can return
`reconnect_required`. Initialize without the old HTTP session header or
restart the stdio connection. Read `genome_summary` and rerun from page one.
Copy the entire next call from `more_results`, including filters, page size,
offset and any continuation. On `invalid_continuation`, discard prior pages
and start the query again. [Session and pagination contract](../specs/mcp.spec.md#continuing-a-list)

**Ambiguous result.** Check the assembly and use a known GRCh37 coordinate
when an rsID has multiple placements. Inspect every returned REF, ALT and
genotype. Multiple compatible raw rows may be valid. Contradictory calls can
make interpretation abstain. If no row is present, check coverage status
and provenance before drawing any conclusion about the reference allele.
When this changes, include the input and expected public behavior in the
relevant locus or coverage regression. [Variant and evidence contract](../specs/mcp.spec.md#8-tools-in-scope--local-data-only)
