# Genoscope architecture

One FastAPI process serves the upload UI and the Streamable HTTP MCP
endpoint. Stdio exposes the same MCP tools. The upload worker stages a
job under `uploads/<job_id>/`, checks local references, normalizes and
annotates the VCF, and builds the SQLite result.

```mermaid
flowchart TD
    Browser["Browser form submits one VCF"] --> Upload["Upload API accepts one VCF and optional BED"]
    Upload --> Worker["Worker validates, annotates and builds SQLite"]
    Worker --> Literature["Literature enrichment uses local indexes and per-upload permissions"]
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
`/current` reports the latest submission separately. A job that has completed
can remain downloadable after a different job takes over. The SQLite export
takes a read-transaction backup, including committed WAL pages, and verifies
the copy before sending it. Optional literature output additionally needs
proof in `meta.literature_v1`. Copying files can invalidate that proof.
[Publication and downloads](../specs/userbackend.spec.md#8-download-endpoints)

## Where decisions live

- `webapp.py` coordinates uploads. `mcp_server/publication.py` verifies and
  activates results. `mcp_server/artifacts.py` checks literature completion
  and `sqlite_export.py` prepares downloadable snapshots.
- `mcp_server/config.py` resolves sources for sessions and requests.
  `mcp_server/pagination.py` binds continuations to a query and activation.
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
