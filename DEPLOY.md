# Deploying genoscope to Fly.io

Hosts the full app (annotation webapp + `/upload` pipeline + `/mcp`) on one
always-on Fly machine, behind auth, with the reference/corpus data on a volume.
Implements `specs/backlog/public-mcp-deploy.spec.md` §5 increments 2–4. Auth
(§1) is assumed already built and configured.

Artifacts: `Dockerfile`, `.dockerignore`, `entrypoint.sh`, `fly.toml`.

## Layout

The image carries only the app + toolchain (~no large data). The ~36 GB of
reference/corpus and the writable `uploads/` live on a single Fly **volume**
mounted at `/data`; the app's `ref/`, `data/`, `uploads/` are symlinks into it
(set up in the Dockerfile, since those paths aren't env-overridable). The data
is **not** downloaded on the server and **not** baked into the image — you push
the already-built local artifacts onto the volume once (step 3).

## 1. One-time setup

```sh
fly launch --no-deploy        # or: fly apps create <app>; then edit fly.toml `app`/`primary_region`
fly volumes create genoscope_data --size 80 --region <region>   # match fly.toml mount + region
```

## 2. Secrets (spec §3)

Never set `GENOSCOPE_REQUIRE_AUTH` (that's the local bypass). With `APP=https://<app>.fly.dev`:

```sh
# Self-hosted OAuth AS
fly secrets set GENOSCOPE_AS_ENABLED=1
fly secrets set GENOSCOPE_AS_SIGNING_KEY="$(python -m mcp_server.auth_server genkey)"
fly secrets set GENOSCOPE_AS_USERNAME=<you>
fly secrets set GENOSCOPE_AS_PASSWORD_HASH="$(python -m mcp_server.auth_server hash '<password>')"
fly secrets set GENOSCOPE_AS_CLIENT_ID_ALLOWLIST=<connector client-id hosts, comma-sep>

# Resource-server side — point at our own URL
fly secrets set GENOSCOPE_OAUTH_ISSUER="$APP"
fly secrets set GENOSCOPE_OAUTH_JWKS_URL="$APP/.well-known/jwks.json"
fly secrets set GENOSCOPE_OAUTH_RESOURCE="$APP/mcp"
fly secrets set GENOSCOPE_ALLOWED_SUBJECTS=<you>     # = GENOSCOPE_AS_USERNAME

# Literature pipeline (NCBI E-utilities / PMC)
fly secrets set NCBI_EMAIL=<email> NCBI_API_KEY=<key>
```

The OAuth gate + self-hosted AS are backed by the shared `mcp_oauth` package (extracted
from this repo). Refresh tokens are **on in prod** via `GENOSCOPE_AS_REFRESH_ENABLED = "1"`
in `fly.toml`'s `[env]`: the access token is short-lived (1h) and the client renews it
silently with a 30-day refresh token instead of re-running the browser login. The source
default is off, so local runs and the hermetic tests are unaffected. Tune with
`GENOSCOPE_AS_ACCESS_TTL` (default 3600s) and `GENOSCOPE_AS_REFRESH_TTL` (default 30d).

## 3. Seed the volume (one-time, ~29 GB)

The volume is empty after creation. Push the pre-built local `ref/` plus the
**universal** query DBs — no re-download, no re-normalize. **Do not push
`pubmed.sqlite`:** it's genome-specific (only papers cited for the served
genome's rsIDs), so the box builds it on first upload (step 4) by fetching the
metadata from NCBI itself. The seeded `snpedia.db` / `litvar_rsid2pmid.sqlite` /
`snpedia_rsid2pmid.sqlite` are universal — they're the rsID→PMID maps the on-box
literature pipeline joins against (and `snpedia.db` is queried directly).

Bring the machine up first so the volume is mounted, then copy over SSH.
**Budget ~1.25–1.75 h** for ~29 GiB on a 60 Mbps (7.5 MB/s) uplink; the 26 GB
dbSNP file is ~88% of that.

**Gzip the uncompressed DBs in transit.** The `.sqlite`/`.db` files are not
compressed and shrink ~2–4× on the wire. The `ref/*.gz` and `*.fa.gz` files are
already compressed — send them as-is (gzip won't help).

```sh
fly deploy                                   # builds image, starts the machine
fly ssh console -C 'mkdir -p /data/ref /data/data /data/uploads'

# Compress the uncompressed DBs locally first (-k keeps the originals):
gzip -k data/snpedia.db data/litvar_rsid2pmid.sqlite data/snpedia_rsid2pmid.sqlite

fly ssh sftp shell <<'EOF'
put ref/dbsnp_GRCh37_chr.vcf.gz       /data/ref/
put ref/dbsnp_GRCh37_chr.vcf.gz.tbi   /data/ref/
put ref/GRCh37_chr.fa.gz              /data/ref/
put ref/GRCh37_chr.fa.gz.fai          /data/ref/
put ref/GRCh37_chr.fa.gz.gzi          /data/ref/
put data/snpedia.db.gz                /data/data/
put data/litvar_rsid2pmid.sqlite.gz   /data/data/
put data/snpedia_rsid2pmid.sqlite.gz  /data/data/
EOF

fly ssh console -C 'sh -lc "cd /data/data && gunzip -f *.gz"'   # decompress on the box
fly machine restart <id>     # entrypoint re-chowns /data/ref, /data/data to appuser
```

Seed the **built** query DBs (`snpedia.db` with its `evidence_tier`/`retracted`
columns + `snpedia_fts` index) — a pre-build copy silently runs degraded
(spec §2).

**Resumability — `sftp put` is not resumable.** If the connection drops mid-file
(most painful on the 26 GB dbSNP), `put` restarts that file from zero. Mitigate:

- Don't let your machine sleep mid-transfer; the Fly machine stays up
  (`min_machines_running = 1`).
- For a resumable transfer of the big file, use `rsync --partial --append-verify`
  over `fly proxy 10022:22` + ssh (requires adding `rsync` to the Dockerfile's
  apt list — it isn't installed by default).
- No-image-change fallback: `split -b 5G ref/dbsnp_GRCh37_chr.vcf.gz part_`,
  `put` the parts (re-`put` only a failed part), then
  `cat part_* > dbsnp_GRCh37_chr.vcf.gz` on the box.

## 4. End-to-end verify (spec §5.3)

```sh
fly status                                   # 1 machine, passing /health check
curl -fsS https://<app>.fly.dev/health       # 200 without auth
curl -s -o /dev/null -w '%{http_code}\n' https://<app>.fly.dev/upload   # 401 (no auth)
```

Then in a browser: log in at `/login`, upload a VCF, watch the job, and confirm
`result.sqlite` lands in `/data/uploads/<id>/`. The MCP server serves the
newest upload automatically (`genome_db_path()` → newest `result.sqlite`).

The same job also **builds the PubMed corpus on the box**: the literature
pipeline resolves the genome's rsIDs → PMIDs against the seeded maps, fetches
~158k PMIDs' metadata from NCBI (multi-hour — sized for in spec §3), writes
`uploads/<id>/pubmed.sqlite`, and `pmid_metadata.py` builds its `articles_fts`
relevance index in the same file. The MCP then serves that file via the
genome-sibling resolution (`config.pubmed_db_path`) — no manual step. Verify
afterwards by calling `search_literature` and confirming it returns ranked hits.
Note: metadata fetching is windowed to bound memory (`pmid_metadata.py`); an
unbounded earlier version OOM-killed the 8 GB host at whole-genome scale.

## PRS catalog rollout (prs-scoring spec)

What runs **automatically**:

- **New upload.** The pipeline estimates a coverage track from the VCF's own depth
  (`estimate_callable_regions.py`, 20 kb gap default), or ingests an uploaded
  mosdepth/BED one. It then precomputes every PRS (`build_prs_precomputed.py`).
- **Deploy / prs.db swap.** At startup, and whenever a `polygenic_scores` query
  finds the served genome's precompute stale, a background
  `build_prs_precomputed.py --if-stale` rebuilds it (~30 min for 2.7k scores). It
  is serialised with the pipeline by a lock file. Its log is
  `uploads/<id>/prs_refresh.log`.
- **Scale-to-zero.** While a pipeline job or refresh runs, the app requests its own
  public `/health` every minute through the Fly proxy (`mcp_server/prs_refresh.py`
  `keep_awake`). This stops `auto_stop_machines` from halting the job. No manual
  `--autostop=off` is needed. The URL is `https://$FLY_APP_NAME.fly.dev/health`;
  override it with `GENOSCOPE_KEEPAWAKE_URL`.

**Manual and off-box (heavy):** rebuilding the reference distributions. It needs
the 1000G panel and hours of CPU, so it runs on a build box (e.g. rz1, which keeps
the EUR panel under `/srv/genex/panel`), never on Fly:

```sh
python build_prs_distributions.py --prs-db prs.db --panel eur.vcf.gz \
    --samples data/1000g_large/samples.panel --population EUR --force --fill-eaf --jobs 8
```

`--fill-eaf` stores the panel's effect-allele frequencies in
`prs_models.panel_eaf`, a separate column that never touches catalog values. It
also backfills `ref_allele`, rebuilds every distribution, and stamps
`prs_meta.distributions_version`. Then copy `prs.db` to `/data/data/prs.db` with a
resumable transfer (see §3) and `fly machine restart <id>`. The startup refresh
then re-precomputes the served genome by itself.

Deploy order does not matter. Code whose scoring version doesn't match prs.db's
stamp **withholds percentiles** (`reference_distribution_outdated` caveat) instead of
serving miscalibrated ones. Raw scores keep working once the automatic refresh has
run. Never use an incremental precompute that reuses old rows (the old off-repo
`/data/build_inc.py` on genoscope-rz): it would bypass the scoring-version check.

## 5. Connect (spec §5.4)

Add `https://<app>.fly.dev/mcp` as a connector — Claude Code first, then
claude.ai web, ChatGPT (Developer Mode), Gemini CLI.

## Auto-deploy (CI → Fly)

Pushes to `main` deploy automatically: `.github/workflows/deploy.yml` runs
`flyctl deploy --remote-only` after the **tests** workflow passes on `main` (gated on
`workflow_run`, so a red suite blocks the deploy). One-time setup — add a deploy-scoped
Fly token as the `FLY_API_TOKEN` repo secret:

```sh
fly tokens create deploy -x 999999h --app genoscope-rz | \
  gh secret set FLY_API_TOKEN --repo ZabelTech/genex
```

The manual `fly deploy` steps above still work for the one-time volume seeding the
auto-deploy assumes already exists.

## Notes

- **Newest-wins genome:** a new upload silently becomes the served genome
  (`mcp_server/config.py::_newest_result`). Intended (spec §6).
- **PubMed corpus is genome-specific and not seeded:** `config.pubmed_db_path`
  resolves it as the served genome's sibling `pubmed.sqlite` (built per upload),
  falling back to `data/pubmed.sqlite` only if that file is seeded — which the
  deploy deliberately doesn't. So the served corpus always matches the served
  genome, and a new upload swaps both together.
- **Retention:** `uploads/` (per-job genomes + full-text bundles) can reach tens
  of GB; the 80 GB volume has headroom but isn't unbounded — prune old job dirs
  under `/data/uploads/` as needed (spec §6 open item).
- **Reference auto-download is preflighted off:** `webapp.py` fails a job fast if
  the dbSNP cache is missing rather than triggering the multi-hour download, so a
  missing seed surfaces immediately instead of hanging a request.
