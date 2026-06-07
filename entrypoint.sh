#!/usr/bin/env bash
# Prepare the root-owned Fly volume (/data) and drop to the non-root app user.
# public-mcp-deploy.spec.md §4 (non-root uvicorn; uploads writable, reference read-only).
set -euo pipefail

# The volume mounts root-owned; create the layout the app's symlinks point at.
mkdir -p /data/ref /data/data /data/uploads

# uploads/ is the only path the app writes (per-job dirs, result.sqlite, full-text
# bundles). Reference + corpus are seeded read-only and only need to be readable.
chown appuser:appuser /data/uploads
# ref/ and data/ hold ~a dozen large files seeded as root via `fly ssh sftp`;
# make them owned/readable by appuser (cheap — few files, metadata-only).
chown -R appuser:appuser /data/ref /data/data 2>/dev/null || true

exec gosu appuser "$@"
