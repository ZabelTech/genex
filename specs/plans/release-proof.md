# Release evidence and promotion hold

**Superseded on 22 December 2026.** A review found that no fix could reach the server while
the hold was in place, and the owner asked for its findings to be fixed.
[Deploy](../../.github/workflows/deploy.yml) now releases the tip of `main` by hand once
its tests have passed. See [Releasing](../../DEPLOY.md#releasing). The process below is
optional and no longer holds a release.

**Decision for [SHIP](evidence-and-operations.plan.md#ship) — hold promotion.**
Keep the serialized successful-main-push check. Replace its provider step
with an explicit failed hold, with no deploy credentials, build, artifact
execution or provider calls. A stale tip can skip with a clear reason. A
failed or ambiguous lookup must fail. Manual review keeps traffic closed
too. This record proposes changes. It does **not** disable the current
workflow. Pause it before any release activity.

## Evidence at 36875fb2d0d59f0f250d34695a31302723fee1f2

| Finding | What can be established locally | Missing link |
|---|---|---|
| F19 | [tests](../../.github/workflows/tests.yml) calls [candidate](../../.github/workflows/candidate.yml) on PR merge revisions and main pushes. The image job checks out that SHA without persisting credentials. [check_image](../../tests/check_image.py) builds a tracked archive, probes and removes its tag. A retained full local ID can be probed without rebuilding. | Required and shuffled JSON uploads run even on failures. The image job exports neither a tested image nor a protected receipt. Its local runtime package list is insufficient. [Deploy](../../.github/workflows/deploy.yml) checks the source tip then invokes a separate remote build. [Base image and apt inputs](../../Dockerfile) float. Actual divergence is unknown. |
| F20 | [Fly](../../fly.toml) checks HTTP on `/health`. [The app](../../webapp.py) reads the commit from process configuration. An empty synthetic reference directory gives HTTP 200 and false readiness. [Image probes](../../tests/image_service.py) already exercise authentication and a synthetic ready state. | No independent report of which instance, image, mount or selection answered a private known query. The successful liveness response does not test admission. |
| F21 | [Migration rehearsal](../../tests/rehearse_migration.py) checks full image IDs and commits, fingerprints the fixture before and after, exercises two forward copies and restores on a separate clone. | A printed fixture ID does not bind the operator's complete stopped snapshot, selected database or deployment settings. Earlier drills do not certify another pair. |
| F23 | Scheduled and manual candidate checks run [check_scale](../../tests/check_scale.py). It expects PRS precomputation skipped and warns above 20%. The performance job does not run on the main push. | No required scored result tied to this run, harness, workload or candidate. |

At this revision all three workflows declare `contents: read`. The
candidate call forwards no secrets. Deploy consumes a separate provider
secret in the final step. Its trigger filters on tests completion and
main, then checks push and success. No job names a protected environment.
Test cancellation by ref is separate from the deployment queue. Neither
the repository's branch protection nor external secrets policy is known.

The deploy workflow pins setup-flyctl at
`bbcd1a56a152a17ba6a0f72011ea586b7364cbaa` and CLI `0.5.38`.
Only `0.4.109` was on the local path. In loopback isolation its help
advertised an image argument for deploy, JSON image details, machine
configuration display, snapshot listing and machine-targeted SSH. These
are discovery hints only. Neither pinned tool behavior nor a provider
response schema is established. No authenticated lookup was attempted.
The existing shell stub requested a fresh build for a current successful
push with no image, report or snapshot. It stopped for PR, stale tip and
lookup failure.

## Local decision and external boundary

Use two separate outcomes. **Local evidence matches** means the selected
files agree with independently pinned expectations at F. **Promotion
held** remains true even on that success. Never provide a promote switch
or accept a payload field that clears the hold.

1. For DRILL retain one tested local candidate by full config ID. Record
   the platform, commit, tracked input and probe archive hashes, resolved
   inputs, package inventory and successful probes against that ID.
   Use `python -m tests.check_image --image-id "$NEW_IMAGE"` on the
   retained build. Capture the two old pairs and clone outcomes from the
   [drill](evidence-and-operations.plan.md#release-drill). Keep actual
   evidence outside source. Record source fingerprints before and after,
   copy IDs, quarantine checks and successful private probes for each pair.
   Capture an exact local image manifest and its
   provenance where available. A hash of an inventory or archive has a
   different meaning from a registry manifest digest. Label each by type.
2. For DECIDE pin these receipts independently at collection, before
   combining them with LOAD. On the same F, verify both old layouts, the
   retained image and snapshot records, then pass the exact supplied
   report bytes to BENCH's checker with independently expected candidate,
   baseline, harness, workload hashes and runner. Hash the bytes checked.
   Require all [scale protocol](evidence-and-operations.plan.md#scale-protocol)
   trials, scored correctness, peak limits and resolution of regressions.
   Keep the lightweight comparison separate. Missing or failed mandatory
   evidence fails this local check. A stub is for wiring tests only.
3. No fake run, registry digest, machine observation, score or snapshot may
   fill an absent field in real evidence. Keep local evidence distinct
   from the external records below. A synthetic match tests comparisons
   only. Even valid local results leave the following holds open.

## What the release owner must prove before changing the hold

The following are logical records, independent of provider field names.
Compare expected values from protected sources against actual observations.
Reject unknown versions, duplicate keys, missing or ambiguous values,
type coercion, stale records and mismatches. Pin exact bytes by SHA-256,
full lowercase commit IDs and positive run and attempt numbers. Protect
the expected hashes separately from the supplied files. Matching a
self-declared set of hashes proves no origin.

| Protected source | Required binding |
|---|---|
| **Run authority** | From the trusted control plane require the intended repository and head repository identities, allowlisted workflow identity, path and revision, completed successful main push, tested head SHA, run ID and current attempt. Require all expected jobs including image and browser to have passed for that revision. Reject forks, PRs, schedule, dispatch, namesakes, superseded attempts and replayed approvals. Bind the exact artifact ID and byte digest from that attempt. Never select by name, branch, SHA alone or “latest”. |
| **Builder and registry** | Build once from the tracked SHA. Capture resolved base platform digest, build recipe, build context, native and Python versions, locked and VCS inputs, builder and probe versions, tested platform and config ID. Bind successful probe receipts to the retained bytes. Verify the registry repository and raw manifest bytes by digest. For an index, verify its digest and resolve exactly one allowed OS, architecture and variant descriptor. Verify the child manifest digest and size, config bytes against its config descriptor and tested ID, platform, layers and correspondence to the tested image. Preserve the mapping through any transfer. Require an immutable digest reference and no rebuild. Reject a tag, a config ID in place of a manifest digest or a provider rewrite without proof. |
| **Release authorization** | Bind run and artifact receipt, registry mapping, settings digest and secret *references*, approved target, protected expected smoke values, scored evidence hashes, rollback record and approval expiry in one reviewed decision. Bind separately produced reports through this decision after measurement. Never reissue a receipt for a different build at the same SHA. |
| **Provider observation** | Independently confirm the authorized organization, app, region, machine ID and running instance revision, deployed repository, resolved platform manifest, actual settings, unique writer and mounted volume ID at `/data`. Check the approved snapshot lineage and restored inventory. Require a private route to that exact instance with public traffic closed. Recheck after smoke and invalidate on any switch. A desired configuration, app-wide image, build argument or proxy reply alone cannot establish this. |
| **Rollback and retention** | Preserve the previous verified image, commit, config, platform, manifest, original volume ID, consistent snapshot ID and full inventory digest, catalogs, selection and expected results, settings and credential retirement state together. Bind a successful isolated restore to this pair. Confirm protected retrieval of both images, reports, receipts and snapshots through the approved rollback and audit window before proceeding. Check expiry, deletion controls and access again at use. No retention period or protected environment is established by the current YAML. |

For origin, require independently verified keyless attestations with
approved issuer, repository, workflow revision, ref, run context, subject
digests and verification policy, or equivalent protected, immutable
custody with independently authenticated receipts and paired approval.
A downloaded file claiming verification is insufficient. Keep the
verifier and policy in a reviewed protected context. Pin action and tool
inputs there. Never run candidate code, restore its caches or source
artifact contents with privileged credentials. Keep PR and test jobs
read-only and secret-free. Limit any future artifact reader to the
required read scope. Separate any protected signer, registry writer and
target-scoped deploy identity. Require independent environment review,
short-lived access and auditable revocation.

Serialize promotion and rollback intent, retaining the `deploy-fly` group
and `queue: max` behavior. Before any future promotion, after waiting,
verification and approvals, read main from the trusted origin again.
Require one exact full SHA for `refs/heads/main`, success and equality to
the tested head. Do not rely on queue order. The tip can still advance
after lookup. Recheck identity and tip before traffic and stop on drift.

## Private smoke and recovery

Keep public liveness minimal. Validate authentication rejection first.
Use a private authenticated connection to the pinned instance with an
independently supplied target. Compare full build version, selection
before and after a fresh read-only probe and the exact expected result.
Keep all subjects, calls, identifiers, direct paths, credentials and
responses out of public health, CI logs and ordinary artifacts.

- For active uploads check `selection_state`, `active_job_id` and the
  bound publication and generation. The latest `job_id` may be a failed
  submission. For direct mode require the verified override and database
  identity from inventory, no active upload and the known result. A
  process-local direct generation can change on restart.
- For intended empty mode require exactly empty, no selected job or
  override and the expected no-genome response. Reject busy, unavailable,
  migration required, unexpected clear, timeout and arbitrary errors.
- With uploads enabled require a ready reference bundle and the
  applicable admission checks. No real upload is part of this probe.
  Reject wrong version, data, result or readiness independently, even
  with healthy reads. Protect smoke material and report only outcomes.
- Follow the [freeze and restore procedure](../../DEPLOY.md#1-freeze-and-inventory).
  Stop admission, drain or account for work, stop traffic and writers.
  Keep the stopped source read-only and preserve the failed candidate.
  Reconcile new submissions. Quarantine questionable and unknown jobs,
  exports, sidecars and overrides outside all serving paths on every
  clone **before** starting even an old reader. Restore only the old pair
  on a separate clone. Verify the saved selection, clean neighbor, denied
  held downloads and unchanged source. Repeat private smoke, reconnect
  and record recovery time and peak space. Keep closed on uncertainty.

**External hold owners.** The release owner must demonstrate pinned
provider digest preservation, control-plane provenance, protected access,
traffic isolation and retention. The operator and a paired reviewer must
supply the matching restore, private smoke, target capacity and approved
absolute budgets. This needs separate authorization. Until then neither
automation nor manual operation is cleared.

## Synthetic handoff to SHIP

Use this invented seed for a positive comparison. It is neither a provider
payload nor a scored report. The ROUTE experiment expands it into separate
protected and observed values.

```json
{
  "repo": "example/fixture", "workflow": ".github/workflows/tests.yml",
  "run": 71, "attempt": 1, "artifact_id": 91,
  "candidate": "ffffffffffffffffffffffffffffffffffffffff",
  "previous": "eeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeeee",
  "platform": "linux/amd64", "machine": "instance-test",
  "source": "stopped", "target": "forward", "rollback": "restore",
  "job": "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa"
}
```

For the fixture use a successful same-repository push at the candidate
tip, separate config and manifest digests, a passing report stub bound to
that SHA, the previous image and snapshot restored onto `restore`, and
the candidate on `forward`. Pin an authenticated expected result and
true readiness. Expect a simulated match for active, direct and empty
with their respective identities and results. Expect promotion held in
all three. Change each join independently, including attempt, tip, artifact,
manifest, settings, machine generation, volume, rollback source, score,
selection and readiness. Require rejection even if a changed report and
its new hash travel together. Replace the stub with BENCH validation in
SHIP and use both actual DRILL records and actual LOAD evidence at DECIDE.
