# Deploying genoscope to Fly.io

Hosts the full app (annotation webapp + `/upload` pipeline + `/mcp`) behind
auth on one Fly machine per app, with the reference/corpus data on a volume.
The checked-in configuration allows the machine to stop when idle and start on
an incoming request. See the [deployment spec](specs/implemented/public-mcp-deploy.spec.md).

Artifacts: `Dockerfile`, `.dockerignore`, `entrypoint.sh`, `fly.toml`, `fly.rz2.toml`.

## Layout

The image carries only the app + toolchain (~no large data). The ~36 GB of
reference/corpus and the writable `uploads/` live on a single Fly **volume**
mounted at `/data`; the app's `ref/`, `data/`, `uploads/` are symlinks into it
(set up in the Dockerfile, since those paths aren't env-overridable). The data
is **not** downloaded on the server and **not** baked into the image — you push
the already-built local artifacts onto the volume once (step 3).

## 0. This release, in order

The uploader builds per-genome data from the original VCF using the installed catalogs.
Every step below has its own section later in this file with the details; this
is the order and what it costs. Nothing here is optional unless marked: a
missing catalog does not break the server, but the tool that needs it reports
itself unavailable, which is the honest outcome and not the intended one.

**Built off the box** (needs disk and network; then seeded onto the volume as
in step 3). The repo carries the pharmacogenomics bundle and the lineage data
files already, so they need no build.

| # | Build | Output | Cost |
|---|---|---|---|
| 1 | `build_clinvar.py --download --download-gencc` | `data/clinvar.db` | ~130 MB |
| 2 | `build_prs_performance.py --src-dir <PGS metadata>` | `data/prs_performance.db` | 3.3 MB; EBI FTP refuses connections intermittently, so use `curl --retry 8 --retry-all-errors --retry-connrefused` |
| 3 | `build_gwas.py --download` | `data/gwas.db` | compare `pairs`, `rsids` and `rows_no_pmid` against the previous build: the count should **fall**, because the UK Biobank cohort check now recognises six more spellings |
| 4 | `build_finer_ancestry.py all --work <dir outside the repo> --ld-regions none` | `data/finer_ancestry.db` | 14.4 GiB download and ~20 GB free for the work dir; **the database itself is 4.3 MB** (20,000 markers, 26 populations, 13 groups). 6 h 17 m measured end to end on rz1 2026-12-13, the `clustered_dropout` measure stage being 7,461 s of it. **Needs a machine named by the owner.** Until it runs, `lineage()`'s finer-ancestry section reports itself not installed |
| 5 | `build_gene_lookup.py --dbsnp ref/dbsnp_GRCh37_chr.vcf.gz --snpedia data/snpedia.db` | updates `snpedia.db` | 15–20 min dbSNP scan. **Until this runs**, `gene_lookup` keeps one symbol per variant, so a finding whose *second* gene is on the ACMG list can still be shown as light |
| 5b | **Automatic since 2026-12-14** — `prepare_catalogs.py`, run as the `catalogs` phase of every genome job. Manually: `python3 prepare_catalogs.py --skip-sites` | adds `genoset_attrs` to `snpedia.db` | seconds; reads `snpedia_pages` in the same file, no network. **Check `genoset_attrs` exists before shipping**: rz2's seeded `snpedia.db` had every other table but this one, so `query_findings(genoset=…)` errored with "genoset table not built" and `query_findings()` silently returned no genoset findings at all — on the rz2 genome that hid three real ones (gs144, gs191 impaired NSAID drug metabolism, gs325). Deriving it on a copy and `mv`-ing the result in avoids writing the live file, which `derive_genosets` does with `journal_mode=OFF`. 284 genosets parsed, 262 with criteria |

**On the box, after the volume is seeded.**

| # | Step | Cost |
|---|---|---|
| 6 | **Automatic since 2026-12-14** — the same `catalogs` phase prepares this before `build_allele_freq.py` runs. Manually: `FREQ_ONLY=1 bash setup.sh` | the prepared 1000 Genomes sites file | 3 m 44 s measured on rz; 5 m 46 s on rz2 including the 1.4 GB download. Output 881 MB + 2.2 MB index; the raw download is deleted afterwards. **Without it `build_allele_freq.py` exits 2 and the genome silently gets no population frequencies** — that is what happened to the 2026-12-12 rz2 upload, and why this is no longer a step anyone has to remember |
| 7 | `build_allele_freq.py --genome uploads/<id>/result.sqlite`, per genome | 4 m 38 s measured; 3 m 47 s on rz2 (4,870,614 rows, 4,072,980 with a frequency, 797,622 not in the sites file). The genome file grows 486 MB → 761 MB (504 → 779 MB on rz2) |
| 8 | `build_genome_summary.py --genome uploads/<id>/result.sqlite`, per genome | **not optional in practice**: without it `genome_summary` takes 20.7 s on a real genome, and `lineage` pays a bounded probe instead of the stored statistics. 29 s to run on rz2. The "well under a second" this used to claim did **not** hold there: with a valid cache (`meta.genome_summary_stats`, row_count matching `variants` exactly) the tool still answers in **2.8 s warm**, so the remaining cost is in the other sections, not the variant scan |

**Checks only real data can make.** Each of these found a defect during this
release, which is why they are listed rather than assumed.

1. **The serious-condition keyword check against the real `gwas.db`** — 143
   matches over the 4,750 strings available offline, all correct there.
2. **`clinical_variants` grades against the real ClinVar**, including that a
   condition naming a gated gene is withheld while its finding is kept.
3. **A clinician's eye on the CYP3A5 line.** Its comparator is the modal allele
   paired with itself, not the population-typical phenotype; it is the one gene
   whose behaviour the fix changed.
4. **`lineage()`'s four sections** (verified once on the real genome: maternal
   H2a1c, paternal I-DF29, 5 of 13 archaic items carried; 1.6 s warm). Finer
   ancestry reported itself not installed until 2026-12-14; with the catalog in
   place it places this genome in group **CEU+GBR at confidence 0.933** using
   19,532 of 20,000 markers, and `lineage()` answers in 2.2 s.
5. **The documented examples** in the docstrings, `skills/genoscope/SKILL.md`
   and `recipes.md`, run against the deployment.
6. **The callable-track scan time** for finer ancestry on a real genome: measured
   2026-12-14 on rz2 at **~1 s** (975-1000 ms over two runs, 19,532 markers used,
   468 missed). The data document still records it as not measured.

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

### Credential lifetimes

The OAuth gate and self-hosted authorization server use the `mcp_oauth` package
pinned in [requirements.txt](requirements.txt). These are the repository defaults.
Each lifetime override is in seconds.

| Credential | Default | Lifetime override |
| --- | --- | --- |
| Browser session cookie | 8 hours (28,800 seconds) | `GENOSCOPE_AS_TOKEN_TTL` |
| OAuth access token | 1 hour (3,600 seconds) | `GENOSCOPE_AS_ACCESS_TTL` |
| OAuth refresh token, when issued | 30 days (2,592,000 seconds) | `GENOSCOPE_AS_REFRESH_TTL` |

### Upgrading clients and retiring credentials

The one-hour default applies to **new** access tokens from the self-hosted
issuer, including renewals. Check for an existing `GENOSCOPE_AS_ACCESS_TTL`
override before upgrading. A positive integer in seconds wins in either
refresh mode. Unset, empty, malformed or nonpositive values use one hour.
Setting `31536000` restores the old year-long exposure for new tokens.

- Both Fly files enable `GENOSCOPE_AS_REFRESH_ENABLED=1`. The application
  defaults to off. Refresh-capable connectors should use `expires_in` to
  renew at `/token` before expiry and store the refresh credential securely.
  The pinned package returns the same static token even with
  `GENOSCOPE_AS_REFRESH_ROTATION=1`. Renewal does not extend its 30-day
  window. Sign in again after refresh expiry or an invalid grant.
- With refresh off, or for clients without a usable refresh token, repeat
  interactive authorization when access expires. Check **each** Claude,
  ChatGPT or other connector after upgrading. Reconnect if it cached the
  previous grant configuration. Update scripts using fixed bearers for
  MCP or uploads to obtain fresh credentials. An expired bearer yields
  HTTP 401. A browser cookie can authorize web uploads independently.
  MCP session IDs and continuations cannot authenticate a request. When
  starting a new MCP session, repeat the query from page one.
- Browser session lifetime, external issuer policy and local stdio are
  unchanged. Existing signed tokens retain their own expiry, including
  previously issued year-long tokens. Changing the password or lifetime
  does not revoke them. Disabling refresh blocks renewal while off.

**Emergency retirement affects every client.** There is no per-token
revocation list. Replace `GENOSCOPE_AS_SIGNING_KEY` with a fresh RSA private
key through the protected secret store. Restart all issuers and verifiers,
retire old instances, and clear any cached JWKS copies. Check that JWKS
serves only the new key and that an old bearer gets 401, an old refresh
grant fails, and a fresh login works. The change also invalidates pending
codes and web sessions. Reauthorize all connectors and browser sessions.
Keep the replacement key through software rollback so old credentials
cannot become valid again.

### Usage logs and retention

The [v2 usage log](specs/implemented/usage-logging.spec.md) records tool names,
timing, outcomes and counts on success and handled failure. Update readers
to tolerate missing `args` and mixed v1/v2 files. Leave
`GENOSCOPE_USAGE_LOG_ARGS` unset for metadata only. Setting it to `1`
records sensitive query values on both outcomes, excluding the continuation
parameter. Use a restricted path and a short diagnostic window if needed.
Set `GENOSCOPE_USAGE_LOG` to a custom file path or to `off` to stop writes.

The default `data/usage.jsonl` persists at `/data/data/usage.jsonl` on Fly.
There is no automatic rotation, expiry or retroactive redaction. Restrict
access, set a retention window and rotate with writers stopped or restarted
to reopen the file. Review existing logs, snapshots and backups for v1
query data and remove expired copies under your retention policy.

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

**ClinVar catalog (`clinical_variants`).** Build `data/clinvar.db` locally from public
data (the ClinVar GRCh37 VCF, about 200 MB, and the GenCC export, both downloaded to a
temporary directory), then seed it like `snpedia.db`. The file is public data and
contains nothing about any person. Refresh by rebuilding and re-seeding; there are no
automatic updates.

```sh
python build_clinvar.py --download --download-gencc     # writes data/clinvar.db
gzip -k data/clinvar.db
fly ssh sftp shell <<'EOF'
put data/clinvar.db.gz                /data/data/
EOF
fly ssh console -C 'sh -lc "cd /data/data && gunzip -f clinvar.db.gz"'
```

**Finer-ancestry reference panel (`lineage().finer_ancestry`).** Build
`data/finer_ancestry.db` locally from public data (the 1000 Genomes phase 3 genotype VCFs,
14.4 GiB downloaded to a directory outside the repo, plus the strict accessibility mask and
the sample panel), then seed it like `clinvar.db`. The build needs `bcftools` and `tabix`
on PATH, about 20 GB free, 4 GB of RAM and roughly 3-6 hours, so it is **not** run on Fly
and not in the Dockerfile. The result holds reference allele frequencies and measured
accuracy figures only — nothing about any person. The panel is optional: without it the
`finer_ancestry` section of `lineage` says `available: false` with the reason that it is
not installed, and every other section works exactly as before
(`mcp_server/FINER_ANCESTRY_DATA.md`).

```sh
python build_finer_ancestry.py all --work /some/dir/outside/the/repo --ld-regions none
gzip -k data/finer_ancestry.db
fly ssh sftp shell <<'EOF'
put data/finer_ancestry.db.gz         /data/data/
EOF
fly ssh console -C 'sh -lc "cd /data/data && gunzip -f finer_ancestry.db.gz"'
fly machine restart <id>
```

`FINER_ANCESTRY_DB` needs no setting in `fly.toml`: the default `data/finer_ancestry.db`
resolves through the `/app/data -> /data/data` symlink, as the other catalogs do. After
seeding, check the section answers: the server logs one `genoscope.finer_ancestry` line per
call with the outcome, the markers used and the elapsed milliseconds. A weak group is no
reason for the section to go quiet: since finer-ancestry D37 there is no accuracy floor, and
every group's measured accuracy is published in the response caveats instead. If the section
is unavailable, the reason names a data or genome cause (panel not installed, unreadable or
incomplete, not whole-genome data, too few usable markers) — read it as given.

**GWAS Catalog mirror (`discover`).** Build `data/gwas.db` locally from public data (the
GWAS Catalog associations, studies and EFO-mapping files, downloaded to a temporary
directory; the 756 MB associations member is streamed out of the zip, not extracted),
then seed it like `clinvar.db`. The result is about 9 MB and holds only replicated
(rsID, trait) pairs — no weights, no genomes, nothing about any person. Refresh by
rebuilding and re-seeding; the catalog releases roughly every two weeks and there are no
automatic updates. The mirror is optional: without it `discover` works exactly as before
and says so in a note, so a stale or missing file degrades rather than breaks.

```sh
python build_gwas.py --download         # writes data/gwas.db
gzip -k data/gwas.db
fly ssh sftp shell <<'EOF'
put data/gwas.db.gz                   /data/data/
EOF
fly ssh console -C 'sh -lc "cd /data/data && gunzip -f gwas.db.gz"'
```

**Rebuild `gwas.db` after this release, and compare the counts.** `_is_ukb_cohort` now
recognises six more spellings of the same cohort (`UKB_PPP`, `UKBB_EUR`, `UKB2`, `UK-BB`,
`U.K. Biobank`, `the UK Biobank`), each of which previously counted as an independent
cohort and so let rule R2 claim a replication it had not shown. A rebuild will therefore
report FEWER replicated pairs than the seeded mirror holds. That is the fix working, not a
regression: compare the new `pairs`, `rsids` and `rows_no_pmid` counts against the old
build report, and expect the pair count to fall. The mirror degrades rather than breaks, so
the old file keeps working until it is replaced.

**Two checks that need the real catalogs** (they cannot be run on a machine with no data):

- Run the seven lenses against the real `gwas.db` and read the `sensitivity` each insight
  carries. The serious-keyword exception list was measured over every trait string
  reachable offline (4,750 of them), but the real GWAS Catalog and SNPedia vocabularies
  are far larger, so a false positive there is likely ("stroke volume" was one such, now
  excepted). Since D49 removed the `highlights` hold-back nothing is hidden by a
  misclassification -- the deck shows the item either way -- but the label is what tells
  an assistant how to phrase a finding, so a light item reading `serious` is still worth
  excepting.
- Have a clinician read the pharmacogene comparator line for **CYP3A5**. The comparator is
  the modal allele paired with itself, derived from the bundle's own CPIC frequencies; it
  gives the right answer for every shipped gene, but it is not the population-typical
  phenotype and a bundle refresh that moves one allele frequency can change which genomes
  get a card.

**Rebuild `gene_lookup` after this release.** `build_gene_lookup.py` now records every
dbSNP GENEINFO symbol for an rsID (joined with `/`), not just the first, so that a serious
gene listed second — dbSNP writes `LOC100996442:100996442|BRCA1:672` — reaches
`discover`'s `sensitivity` rule. The already-seeded `data/snpedia.db` keeps the
single-symbol values until the scan is re-run, so `discover` can still label a finding
`light` whose second gene is in the ACMG list. Re-run the dbSNP scan with the rest of the SNPedia build
(`build_gene_lookup.py --dbsnp ref/dbsnp_GRCh37_chr.vcf.gz --snpedia data/snpedia.db`,
about 15-20 minutes) and re-seed `snpedia.db`. Nothing else depends on the format: both
the `gene=` filter and the displayed gene read the same column, and readers split it on
non-alphanumerics.

No `GWAS_DB` setting is needed in `fly.toml`, the `Dockerfile` or `entrypoint.sh`: none
of them sets `CLINVAR_DB`, `SNPEDIA_DB` or the other catalog variables either. The
default `data/gwas.db` resolves through the `/app/data -> /data/data` symlink and
`entrypoint.sh` already re-chowns `/data/data`. `GWAS_DB` is an override for tests and
local runs only.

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

### Allele frequencies (1000 Genomes): seed and refresh

`build_allele_freq.py` joins every genome against a prepared 1000 Genomes phase 3 sites
file, `ref/1000G_phase3_sites_GRCh37_chr.vcf.gz` (+ `.tbi`, about 1 GB). Without it the
ingest step logs `allele_freq: exit 2 -> skipped` and every consumer reports `not_built`.
`.dockerignore` excludes `ref/` and `*.vcf.gz`, so the file never ships in the image; on
Fly `ref/` is a symlink into the `/data` volume.

(a) Seed the file: either run the new `setup.sh` step on the box (it needs `bcftools`; it
downloads the 1.46 GB EBI file and also runs on a machine whose dbSNP cache already
exists), or copy a prepared file, in the style of the seeding above:

```sh
fly ssh sftp shell <<'EOF'
put ref/1000G_phase3_sites_GRCh37_chr.vcf.gz      /data/ref/
put ref/1000G_phase3_sites_GRCh37_chr.vcf.gz.tbi  /data/ref/
EOF
fly machine restart <id>     # entrypoint re-chowns /data/ref
```

(b) After a reference update, refresh frequencies and the cache for each
current-format upload. Re-upload incompatible genomes first.

```sh
python build_allele_freq.py --genome uploads/<id>/result.sqlite     # about 2 minutes
python build_genome_summary.py --genome uploads/<id>/result.sqlite  # plus the stats scan
```

Refresh a live genome while the server is idle: the build streams the file
without holding a lock, but its final table swap takes the write lock for about 10 to 30
seconds, and MCP tool calls on that genome in that window can fail with `database is
locked`. It needs about 600 MB of free disk next to the genome (the staging file, removed
afterwards, plus a rollback journal about the size of the old table during the swap) and
about 400 MB of memory (measured 359 MB for a 403,000-row contig). Rerunning `build_allele_freq.py` without rerunning `build_genome_summary.py`
makes `genome_summary` use its slow live path (about 12 s) until the second script runs.

If a refresh is interrupted (killed, machine restart), rerun `build_allele_freq.py` for
that genome before anything else: a kill during the swap leaves `result.sqlite-journal`,
and until SQLite rolls it back every read-only open of that genome (every MCP tool) fails
with "attempt to write a readonly database". The script's first step opens the genome
read-write once, which performs the rollback and leaves the old table intact.

(c) `ALLELE_FREQ_SITES=<path>` overrides the sites file location (a named path that is
missing makes the build fail with exit 1; a missing default path is "skipped", exit 2).

(d) `setup.sh` overrides: `FREQ_ONLY=1` runs only this step (no reference prep, no dbSNP,
no `samtools` check); `FREQ_RAW=<bgzip VCF>` (with its `.tbi`) uses a local copy instead
of the download and skips the size check; `FREQ_REF=<fasta>` is the reference for `norm`
(uncompressed or bgzip, not plain gzip); `FREQ_OUT=<path>` is the output file.

## 4. End-to-end verify (spec §5.3)

```sh
fly status                                   # 1 machine, passing /health check
curl -fsS https://<app>.fly.dev/health       # 200 without auth
curl -s -o /dev/null -w '%{http_code}\n' https://<app>.fly.dev/upload   # 401 (no auth)
```

Then in a browser, log in at `/login`, upload a VCF and watch the job.
Verify that status is `done` and that the SQLite download and MCP results are
available. With automatic selection, MCP serves the genome with the newest
publication marker. The web status page can reattach to a newer unfinished job
while MCP continues to serve the last published genome.

The single-machine idle-stop settings in both Fly files supersede the
deployment spec's original always-on guidance. The app makes best-effort public
`/health` requests through the Fly proxy while annotation or a PRS refresh runs.
A stop or restart interrupts in-memory work. On restart, completed jobs recover
status and downloads from the volume. An interrupted annotation can appear in
the status UI as an error without downloads. Reprocess the original VCF and
any supplied coverage BED as a new job.

The same job also **builds the PubMed corpus on the box**: the literature
pipeline resolves the genome's rsIDs → PMIDs against the seeded maps, fetches
~158k PMIDs' metadata from NCBI (multi-hour — sized for in spec §3), writes
`uploads/<id>/pubmed.sqlite`, and `pmid_metadata.py` builds its `articles_fts`
relevance index in the same file. The MCP then serves that file via the
genome-sibling resolution (`config.pubmed_db_path`) — no manual step. Verify
afterwards by calling `search_literature` and confirming it returns ranked hits.
Note: metadata fetching is windowed to bound memory (`pmid_metadata.py`); an
unbounded earlier version OOM-killed the 8 GB host at whole-genome scale.

### Rehearse locally before deployment

Run `python -m tests.check_image` from the candidate commit. The image check
uses fresh Docker volumes and synthetic fixtures. It checks the served commit
through `/health`, publishes a synthetic upload, restarts the container on the
same volume and checks that MCP still serves the published result. It also
interrupts a second upload before publication and checks recovery on restart.
The [candidate checks](tests/README.md#candidate-checks) include the Docker
rehearsal, the shuffled suite and the mutation checks.

## Deploying the current upload format

**Keep the original single-sample VCF and matching coverage BED, if supplied.**
Reprocess incompatible uploads as new jobs. Keep the previous files until the
new result has been verified. There is no in-place upgrade of an old upload.

- Automatic selection requires a positive `meta.published_ns` written by the
  worker. Jobs without the marker are ignored. `pending` never qualifies.
- The server expects the complete `variants` and `meta` tables produced by
  `webapp.py`. A VCF may lack DP or GQ. The parser stores those values as NULL.
  An explicit `GENOME_DB` selects a database directly and uses the same schema.
- Direct `GENOME_DB` reads require `meta.build` to identify GRCh37. The aliases
  `hg19`, `b37`, and `37` are accepted. Missing, unknown, and incompatible values
  return a structured error. Reprocess the original VCF with the current uploader
  against the supported GRCh37 reference. Obtain a GRCh37 VCF first if the source
  uses a different assembly. Verify the new result, then point `GENOME_DB` at its
  `result.sqlite` and reconnect MCP clients.
- Coverage is optional. A supplied or estimated track must include its source
  and revision in `callable_regions_meta`. A nearby BED filename cannot establish
  how the track was made.
- A per-upload PubMed corpus requires the current evidence and MeSH columns.
  Recreate incompatible corpora from their source data. Stale or incomplete
  per-genome PRS caches can be regenerated against the installed catalog.

### Catalogs and verification

1. For a catalog built with the old coordinate fallback, ingest the original
   GRCh37-harmonised PGS files into a fresh database with `build_prs_models.py`,
   preserving the category map. Check the skipped scores and dropped rows.
   Incremental mode retains existing models. Rebuild any model previously
   imported from a partial file from its complete source. For every upgrade
   from scoring v2 to v3, regenerate reference distributions with
   `--force --population EUR --fill-eaf` as shown below. The server withholds
   percentiles from earlier scoring versions until this step succeeds.
2. Run `python build_pop_freq.py data/snpedia.db` to apply the strand and
   missing-cell corrections. Install the final PRS catalog at its serving
   path before refreshing genome scores. The freshness check includes file
   identity.
3. Upload the original VCF and any matching coverage BED. The pipeline
   generates the coverage track, scores, frequencies, summary and literature
   corpus when their inputs are available. Review failed or skipped steps.
4. Verify the selected job, its coverage source and its score freshness.
   Check known filtered positions if the raw input contains any. Confirm that
   the summary's row count matches the new genome.
5. If the same LD map was imported under different population labels such
   as `EUR` and `eur`, reload that population once from its authoritative BED.
   The reader leaves affected findings ungrouped until the ambiguity is
   removed. A single existing label needs no migration.

   ```sh
   python build_ld_blocks.py eur_ld_blocks.bed --snpedia data/snpedia.db --population EUR
   ```

## PRS catalog rollout (prs-scoring spec)

### Automatic scoring and recovery

After ingesting a supplied coverage BED or estimating coverage from the VCF
(20 kb gap by default), the upload worker attempts to score the catalog. A
missing catalog marks this step `skipped`. A blocked write or timeout marks it
`failed`. Either way, an otherwise successful annotation can still publish.

Web startup checks the served genome against the installed catalog. A
`polygenic_scores` query also triggers a check if it matches scores but none
has a usable cached result. The `prs_precomputed` error reports whether
a refresh started or was already running. In either case, check progress
before retrying. If no refresh started, retry the query and investigate a persistent
error using the steps below. One refresh on rz2 took 112 minutes for about 2,700
scores. Duration varies with the inputs and any wait for another writer.

1. Check `uploads/<id>/prs_refresh.log` for `started`, `succeeded`,
   `skipped (no catalog)`, `failed` or `timed out`. Success also covers a
   cache that became fresh while waiting. The application logger records
   skipped triggers, thread startup failures and local log failures.
   The upload step reports its outcome separately in `run.log`.
2. Verify that every writer uses the same genome path on a filesystem that
   supports `flock`. The app user needs permission to create the sidecar
   `result.sqlite.prs-precompute.lock` beside the genome and open it for
   writing. **Leave the sidecar in place.** Its presence alone does not mean
   a writer is active. Deleting it can let writers lock different files.
3. Both managed PRS commands have a six-hour limit including lock wait.
   If a writer dies, **leave `result.sqlite-journal` in place**. SQLite
   may need it to restore the previous commit. After a failed PRS step and
   at web startup, the app tries to recover under the same lock without
   waiting for another writer. Startup checks uploads even without a PRS
   catalog. If `GENOME_DB` is set, startup checks only that database.
4. If the log says `journal recovery deferred` or `/current` keeps
   returning 503, check for an active writer and verify write access to
   the database and its directory. Until the app can read publication
   timestamps, automatic selection cannot safely choose a genome. Once
   the writer has finished, restart the app or retry the published job
   directly. A fresh commit made just before timeout needs no rebuild.
   Set `JOB_ID` to the published job's ID and run this from the app root
   as the app user, using the final catalog path.

   ```sh
   python build_prs_precomputed.py --if-stale \
       --genome "uploads/$JOB_ID/result.sqlite" --prs data/prs.db
   ```

   The direct CLI waits for the lock without the web worker's deadline.
   Exit 0 means rebuilt or already fresh, 2 means the catalog is missing,
   and 1 indicates failure. Resolve permission or input errors before
   retrying. For an incompatible genome, reprocess the original VCF and
   any supplied coverage BED as a new upload. Verify the result with
   `polygenic_scores` before retiring any inputs.

During upload or refresh, the app makes best-effort requests to
`https://$FLY_APP_NAME.fly.dev/health` every minute by default to reduce
idle stops. Override the URL with `GENOSCOPE_KEEPAWAKE_URL`. A restart
can still interrupt a job.

### Rebuild reference distributions off the serving machine

This step needs the 1000G panel and hours of CPU. Run it on a build box
such as rz1, which keeps the EUR panel under `/srv/genex/panel`.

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

On each push to `main`, [tests](.github/workflows/tests.yml) runs both test
suites and calls [Candidate checks](.github/workflows/candidate.yml) on the same
commit. The candidate job runs publication checks and verifies that the tests
detect deliberate faults in a disposable copy. To reproduce it locally, check
out the logged SHA and run `python -m tests.check_candidate` with the logged
`PYTHONHASHSEED`.

[Deploy](.github/workflows/deploy.yml) runs `flyctl deploy --remote-only` for
that commit only after the push workflow succeeds. Nightly and manual candidate
runs also measure ancestry latency and cannot trigger deployment.

For one-time setup, add a deploy-scoped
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
