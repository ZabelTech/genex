#!/usr/bin/env bash
# Prepare the root-owned Fly volume (/data) and drop to the non-root app user.
# public-mcp-deploy.spec.md §4 (non-root uvicorn; uploads writable, reference read-only).
set -euo pipefail

# The volume mounts root-owned; create the layout the app's symlinks point at.
mkdir -p /data/uploads
# Lock the stable directory before touching permissions or any volume content.
# Ignore the runtime Python path and site hooks while still privileged.
exec 9</data/uploads
python -I -S -c 'import fcntl; fcntl.flock(9, fcntl.LOCK_EX | fcntl.LOCK_NB)'
mkdir -p /data/ref /data/data

# uploads/ is the only path the app writes (per-job dirs, result.sqlite, full-text
# bundles). Reference + corpus are seeded read-only and only need to be readable.
find -P /data/uploads -maxdepth 0 \( ! -user appuser -o ! -group appuser \) \
    -execdir chown -h appuser:appuser {} +

# Only repair mismatches. Reapplying the same ownership changes ctime and
# invalidates cached PRS results. Do not follow symlinks during the repair.
find -P /data/ref /data/data \( ! -user appuser -o ! -group appuser \) \
    -execdir chown -h appuser:appuser {} + 2>/dev/null || true

if [[ "${1##*/}" == uvicorn ]]; then
    export GENOSCOPE_ENTRYPOINT_PID=$$
else
    # Tooling (e.g. isolated migration probes) acquires its own leases.
    exec 9<&-
fi
exec gosu appuser "$@"
