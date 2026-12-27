# Public deploy image — full genoscope app (webapp + /upload pipeline + /mcp).
# public-mcp-deploy.spec.md §3. The ~36 GB of reference/corpus data does NOT live
# here; it is seeded onto a Fly volume mounted at /data (see DEPLOY.md). The app's
# ref/, data/, uploads/ are symlinked into that volume.
FROM python:3.12-slim

# Annotation toolchain (bcftools/samtools, tabix provides bgzip+tabix) + curl/ca-certs
# for the literature pipeline's NCBI calls + gosu to drop privileges past the
# root-owned volume mount + git so pip can install mcp-oauth from its public repo
# (requirements.txt). awk/gzip/tar are already in the slim base.
RUN apt-get update && apt-get install -y --no-install-recommends \
        bcftools \
        samtools \
        tabix \
        curl \
        ca-certificates \
        gosu \
        git \
        rsync \
    && rm -rf /var/lib/apt/lists/*

ENV PYTHONUNBUFFERED=1

WORKDIR /app

# Dependencies first for layer caching (requirements change rarely vs. app code).
COPY requirements.txt constraints.txt ./
RUN python -m pip install --no-cache-dir -c constraints.txt -r requirements.txt \
    && python -m pip check

# App code. ref/, data/, uploads/, .env, .venv are excluded via .dockerignore —
# the data lives on the volume, secrets come from `fly secrets`.
COPY . .

# Build-time git commit SHA, surfaced by /health (the container has no .git).
ARG GIT_COMMIT_SHA=unknown
ENV GIT_COMMIT_SHA=$GIT_COMMIT_SHA

# Run as non-root (spec §4). The volume mounts root-owned at runtime, so the
# entrypoint creates/chowns the writable dirs and execs uvicorn via gosu.
RUN useradd --system --create-home --shell /usr/sbin/nologin appuser

# ref/, data/, uploads/ are resolved at the app root by webapp.py / annotate_vcf.sh
# / mcp_server.config (not env-overridable), so point them at the mounted volume.
# Targets are created by the entrypoint when the volume is present at runtime.
RUN rm -rf /app/ref /app/data /app/uploads \
    && ln -sfn /data/ref     /app/ref \
    && ln -sfn /data/data    /app/data \
    && ln -sfn /data/uploads /app/uploads

ENTRYPOINT ["/app/entrypoint.sh"]
CMD ["uvicorn", "webapp:app", "--host", "0.0.0.0", "--port", "8080"]
