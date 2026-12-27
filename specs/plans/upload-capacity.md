# Upload capacity and recovery contract

[**LIMIT**](evidence-and-operations.plan.md#limit) · F15–F17 · input to [BOUND](evidence-and-operations.plan.md#bound)

One operator, one LOCK owner per volume. Refuse work that cannot fit. Never make space by evicting results. The numbers below are conservative **engineering defaults** for implementation and fault tests. They do not establish host capacity, approval to change retention, or support for every file under the wire limit.

## Evidence at EXIT

At `36875fb2d0d59f0f250d34695a31302723fee1f2`, use the disposable indexed reference, single worker and masked optional enrichment of `tests.test_reference_bundle.ReferenceBundleTests`. In the isolated Linux runner, allocation is `st_blocks × 512`. Count directories too. These are point measurements, excluding reference setup and unrelated files.

| Probe | Observation |
|---|---|
| POST the 448-byte `UPLOAD_VCF` with the 12-byte BED `chr1\t0\t1\t30\n` | Done and selected. Job directory including its contents occupied 86,016 allocated bytes and 8 inodes. The DB had 14 × 4,096-byte pages. |
| Update one meta value in an immediate transaction on this disposable DB, inspect the rollback journal, then roll back | 4,616 journal bytes occupied 8,192 bytes beyond the DB. |
| Keep two `SQLiteDownload._prepare` streams open | Each held 57,344 allocated bytes and one inode with link count zero. Close both. |
| Hold the executor with an event. POST two requests sequentially, each with two 1,048,577-byte synthetic parts. Inspect rolled file descriptors before saving, then both directories before releasing the worker. | **202, 202** where the second should be busy. Each part already occupied 1,052,672 unlinked bytes at save time. Both queued directories together occupied 4,227,072 bytes and 8 inodes. Cleanup returned 409. Both invalid inputs failed after release and the healthy selection survived. |
| Gzip 4,096 repetitions of that BED line with zero timestamp | 145 bytes encode 49,152 bytes. This tests expansion only. The repeated intervals are not an accepted track. |

The queue observation is cumulative. The two requests' temporary files were not all open simultaneously. Neither a fixed compression ratio nor these small allocation samples predict a large job.

## Budget to inject

Use immutable limits, an injectable per-root capacity probe and owner-scoped leases. Sizes use binary MiB/GiB. Positive integer ceilings are inclusive. Require one total upload across intake, submission, queue and worker. At most one may be queued **or** processing, with zero waiting behind active work. Keep the slot until the last worker, child, parser and file has finished. Allow one concurrent SQLite export and one supervised refresh, each charged independently. A second request in any occupied class gets 409 immediately. The slot is a server-generated lease, independent of the content length, job bookmark and client connection.

| Charge | Byte ceiling | Inodes | Where and what to include |
|---|---:|---:|---|
| P, multipart spill | 1 GiB | 8 | Actual parser temp filesystem. Include rolled, unnamed and deleted-open files, even for requests later rejected. Direct bounded streaming may omit proven absent copies. |
| J, one upload | 8 GiB | 8,192 | Job directory on uploads, including both saved inputs, permissions, metadata, logs, work and finished artifacts. Includes the 2 GiB maximum result DB. |
| T, transient work | 4 GiB | 1,024 | Controlled temp root for `annotate_vcf.sh`, query error files, SQLite sorts, child scratch and other spills. Share this total or split it into disjoint fixed sublimits for overlapping writers. |
| C, one catalog build | 2 GiB | 64 | Alongside the resolved SNPedia DB for the full `.genosets.tmp` copy, changes, journals and locks. Zero only if writes are prevented. |
| X, one export | 4 GiB + 16 MiB | 32 | Source job filesystem. Reserve up to twice the page image plus 16 MiB for scratch, journals and sidecars. |
| W, one managed refresh | 3 GiB | 128 | Additional space alongside the selected genome, including logs, sidecars and rollback. Charge its temporary spills under T too. |
| M, owner control files | 16 MiB | 128 | Upload root, including registry, bookmark, initialization, locks, recovery records and temporary replacements. Keep this allowance available through teardown. |
| Retention pool | 16 GiB | 16,384 | **16 job directories maximum**, including selected, old, legacy, failed, interrupted, partial and promised jobs. J belongs inside this pool. |
| H, untouched headroom | 1 GiB | 2,048 | Once per writable physical filesystem. Increase for measured metadata, allocator overhead, competing writers or recovery requirements. |

A small policy test can inject P/J/T/C/X/W/M of 4/32/16/8/16/12/1 MiB and 8/64/32/8/8/8/8 inodes, 4 MiB DB, 64 MiB/128 inodes across two jobs and H of 2 MiB/16 inodes. Scale export overhead to 1 MiB, file limits to 1 MiB each and decoded limits to 2 MiB each. Use fake counters or isolated enforced quotas with small fixtures. Never exhaust a host. Keep invalid, negative or missing configuration from turning into unlimited service.

### Intake and expansion

* Authenticate first. Acquire the slot and space before the first body read, automatic FastAPI form parsing, spool, bookmark or job creation. Cover direct service entry points too. A buffering proxy needs its own bound before the app or streaming with buffering disabled.
* One required VCF and at most one BED, 500 MiB apiece, 1,000 MiB total file bytes. Bound the raw body to 1,001 MiB including framing. Accept only the six named optional scalar fields once each (name, sex, age and the three permission flags). Limit scalar payloads to 4 KiB each and combined multipart headers, boundaries, fields and other overhead to 1 MiB. Keep parser buffers bounded. Reject unexpected, duplicate and oversized parts before writing them. Count actual chunks including chunked bodies, even with no or incorrect length. Reject inconsistent framing. A declared length may reject early but cannot discount a lease.
* Bound decoded VCF and BED separately at 4 GiB each including plain data and all concatenated gzip/BGZF members. Stream in bounded chunks through EOF and check integrity before any unrestricted native read or annotation. Reject truncated, corrupt or unaccounted streams. A byte ceiling on compressed input cannot bound allele splitting, sorting, indexes or literature. Bound header and record buffers, worker fanout and time too. Start with 8 MiB headers, 1 MiB per line, 256 declared contigs and four annotation workers (respect smaller CPU allocations). Suggested backstops are a 60 s idle read, 1 h total intake, existing 2 h pipeline and 6 h per optional script ceilings, and 24 h total worker time. Preserve stricter step timeouts.
* Charge overlapping normalized `prepped.vcf.gz` and index, lists, parallel contig parts and tool temporaries to T, final annotated gzip and index to J. Count the staged `.parse-*` DB, variant and alias indexes, coverage and masks, PRS tables, frequency staging `.freq.tmp`, summaries, lock files, rollback journals, WAL/SHM, `.literature-*`, reports, TSV, PubMed DB, individual XML, manifest and simultaneous archive under J. Same-device rename transfers a charge. Copies need both sides until deletion. In-memory journals, buffers and tmpfs also consume memory. Keep the separate LOAD memory gate.
* Reference, sites and corpus are existing occupancy. Check actual resolved paths including configured overrides. `prepare_catalogs.py --skip-sites` can still copy and replace the shared SNPedia DB. Prefer prebuilt read-only catalogs. If mutable, serialize the copy under C and verify room before replacement, including the old inode while any reader holds it. Without containment, skip the write and expose the optional failure. Never treat a missing table as a successful rebuild.
* Admit managed PRS refresh via LOCK's owner lifecycle through child exit and journal recovery. Include any permanent growth against both the job and retention limits before starting (reserve W as growth if no tighter bound exists). Direct genomes need their own filesystem checks. Defer a refresh that cannot fit. Pin an export's identity and read transaction. Use `page_count × page_size` from that view, including committed WAL data, even on range requests. Refuse over-limit images. Hold X through backup, integrity check, unlink and **last stream close** on success, error or cancellation. Pin other artifact reads against deletion too.

## Atomic test and hard stops

Resolve the actual existing parent of each destination. Pin its identity and account by filesystem, combining aliases, bind mounts and shared backing stores. Apply narrower user, project or container quotas as additional constraints. If roots differ, run every test for each root's own charges. No borrowing free space across mounts. Force temp destinations before first use (including Python's cached tempdir, child `TMPDIR` and SQLite scratch). Account for fallback locations or prohibit fallback. Reject uncertain mounts, missing inode accounting without an equivalent enforced bound, unreadable inventory and changed roots.

Under one short owner mutex compare and reserve all resources together. Keep LOCK's ownership and publication order. Never wait for I/O, children or publication locks while holding a conflicting admission lock. Expensive scans can use a versioned snapshot with a retry on change. Check each vector component independently.

```text
free[f] = (f_bavail × f_frsize, f_favail) from statvfs as service user
remaining[f] = sum over live leases of (ceiling[f] − proven still allocated[f])
admit iff free[f] >= H[f] + remaining[f] + new[f]   for every writable f
also require remaining + new <= available quota in every applicable quota domain
and retained + promised growth + new retained <= retention pool (bytes, inodes, jobs)
```

Round reservations up to allocation units. Measure allocated blocks and unique inodes, counting directories and open unlinked files. Bound logical sizes separately. Do not follow job symlinks or grant credit for unverified links, sparse holes or future cleanup. Existing files already reduce free space. Credit only distinct live allocations known to be reflected in the same or earlier free-space sample. With uncertain credit, reserve the full remaining ceiling conservatively. Never deduct a previous high water mark after files have shrunk. Split a live job's charge between measured occupancy and outstanding promise exactly once. Reserve one retention slot and full J before spooling. At terminal handoff convert J into actual retained usage atomically. Preserve charges for residue. Serialize release by lease identity. Transfer responsibility to the executor only after a successful submit. A late cancellation must neither delete accepted work nor release a newer reservation.

Recheck before saving, launching each costly phase, building or committing DB/index/journal work, archiving, publishing, refreshing and snapshotting. Stop on lost headroom, exhausted allowance or new pressure. An outside writer can still consume free space after a check. Isolate other writers or reserve their maximum as well. Treat short writes, `ENOSPC`, `EDQUOT`, `SQLITE_FULL` and sync errors as failures.

**Checks do not enforce disk limits.** For unknown expansion use an enforced block **and** inode quota or a dedicated bounded filesystem covering every writer and descendant. Verify the enforced limits and remaining quota before launch. Include anonymous temp files and metadata. No unconstrained side paths. Within a shared quota also enforce class limits, or partition it into separately bounded work areas. Keep H and the prior result outside the new work allowance.

For a controlled runner without project quotas, use a demonstrably finite write set. Reserve every possible output and temporary inode in advance, bound each writer before its first write and require the sum of rounded maxima plus filesystem overhead to fit. For example, cap the contig set before launching annotation, count both fixed files and all per-contig files, and impose an inherited hard file-size limit on the isolated child tree. Bound service writes before each chunk. Account separately for SQLite page ceilings, journal and sort files. A per-file limit alone, a poller or a directory scan after completion cannot enforce an aggregate. If file count, size, spill location or allocation overhead cannot be bounded, refuse that operation before starting it. Test fault injection proves error handling only. An installation still needs proof of its containment mechanism.

## 80 GB worksheet

[DEPLOY](../../DEPLOY.md#layout) and [fly.toml](../../fly.toml) describe about 36 GB static on a nominal 80 GB shared volume. Use decimal GB here and count P and T on that volume for the shared case. The optimistic nominal remainder is 44,000,000,000 bytes before uploads, formatting and any other occupancy.

| Simultaneous charge on one filesystem | Bytes | Inodes |
|---|---:|---:|
| Full retention pool including previous result, new J and any reserved permanent refresh growth | 17,179,869,184 | 16,384 |
| P + T + C + X + W + M + H | 16,139,681,792 | 3,432 |
| Total above static | 33,319,550,976 | 19,816 |

This deliberately sums maxima even when phases can be serialized. A previous 8 GiB job and a new 8 GiB reservation fill retention. Defer permanent refresh growth unless room is available. Another simultaneous POST gets 409 with zero additional spool. The nominal 10,680,449,024 bytes left over do not prove that the filesystem or quotas can supply 19,816 additional inodes. With a separate shared spool and scratch filesystem, that device alone needs P + T + H = 6 GiB and 3,080 inodes. Subtract only P and T from the first device's requirement. Keep H on both.

As a stress comparison, two 20 GB results plus 36 GB static leave only 4 GB. The same transient and headroom allowance would exceed nominal capacity by 12,139,681,792 bytes. Such a legacy result remains protected and already exceeds the default retention pool. Return 507 on new work. Never count future deletion of the selected job as space for its replacement.

## Failure, restart and retry tests

| Exercise with a healthy neighbor | Required outcome and next step |
|---|---|
| Race two streams before parsing, with and without lengths. Repeat during queue, processing, export and cleanup. | One winner per slot. 409 busy before losing intake spills. Retry only after the active operation finishes. Reads remain available where safe. |
| At limit, then one byte or one part over, malformed lengths, empty, duplicate, corrupt or expanding inputs | Valid boundary proceeds. 413 for size and 400 for malformed input before acceptance. Stop before writing past the cap. After 202 report a terminal error with phase and corrective action. |
| Exact headroom then one byte or inode short on each device, aliased roots, competing export, retained count full | 507 on insufficient capacity, including retention. No write on refusal. Recheck after a simulated free-space drop. 503 on unknown state or broken probes. |
| Cancellation before submit, executor enqueues then raises, partial save, timeout, child failure or disk error during normalization, DB, optional work, snapshot or publication | Reap and close first. Reject failed submit with 503. Report storage failure explicitly, including optional failure without a false success. On storage or containment loss fail closed before activation, even inside a best-effort stage. No partial downloads or switch on fatal failure. Preserve a verified switch already made visible. Abort a failed stream after headers. One idempotent release even if multiple callbacks fire. |
| Kill owner during intake, worker, export or activation. Restart twice with an orphaned child and an unrelated old job. | LOCK excludes overlapping recovery. Reconcile from disk, including leftovers and hot journals. No duplicate reservations or automatic resubmission. Verify previous or already committed selection and show interrupted work separately. |
| Cancel deletion, try while busy, then inject partial removal after confirmed clear | Cancel changes nothing. Refuse while any targeted work or reader is live. A durable clear stays cleared on partial deletion. Report 503, recount survivors and allow deliberate retry. |

On startup acquire LOCK before mutation. Keep intake closed through reconciliation. After confirming no surviving writer or reader, recover journals and reclaim only positively identified transient scratch and abandoned leases. Inventory persisted directories, interrupted jobs and control files. Keep uncertain files charged and inaccessible pending inspection. Remove abandoned unaccepted partials only when their provenance is certain. Keep accepted but unfinished jobs visible as interrupted with no download links. A bookmark is progress information. Only the verified publication registry selects a genome. Missing, malformed or copied permission records grant nothing. Never infer a selection or permissions from timestamps.

1. Check current selection and the last job's status after any disconnect. Wait on 409. A lost response after submission can still leave live or completed work.
2. On 507 identify the constrained class and logical storage area (keep paths and private inputs out of responses), inspect both counters and quotas, and let downloads finish. Verify backups, rollback needs and retention obligations. Provision space or explicitly confirm removal of verified inactive, unused jobs. Never silently prune. A clear-all action must disclose that it also clears the selected result. Avoid it when preserving that result. Re-inventory after any failure.
3. On 503 reconcile owner, storage and selection before retry. For an interrupted upload verify the original files, submit afresh with the intended subject and explicit per-upload permissions, and verify status, active identity and downloads. No automatic replay, inherited consent or partial resume.

**Operator hold.** Record actual mount and quota topology, allocation units, free and peak blocks/inodes including deleted-open files, catalogs and prior retention on approved disposable equivalents. Exercise simultaneous requests, expansion, fragmented coverage, optional products, refresh, long downloads and recovery at the intended concurrency. Record failure phase, elapsed time, memory and residual headroom per run. Reconcile against [LOAD](evidence-and-operations.plan.md#load) and the target's measured limits. The operator owns absolute limits, acceptable replay time, retention and backup decisions. Neither this worksheet nor passing synthetic tests authorizes production work.
