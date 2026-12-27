# Deploying genoscope to Fly.io

[Releasing](#releasing) describes how a change on `main` goes live.

Hosts the full app (annotation webapp + `/upload` pipeline + `/mcp`) behind
auth on one Fly machine per app, with the reference/corpus data on a volume.
The checked-in configuration allows the machine to stop when idle and start on
an incoming request. See the [deployment spec](specs/implemented/public-mcp-deploy.spec.md).

Artifacts: `Dockerfile`, `.dockerignore`, `entrypoint.sh`, `fly.toml`.

## Layout

The image carries only the app + toolchain (~no large data). The ~36 GB of
reference/corpus and the writable `uploads/` live on a single Fly **volume**
mounted at `/data`; the app's `ref/`, `data/`, `uploads/` are symlinks into it
(set up in the Dockerfile, since those paths aren't env-overridable). The data
is **not** downloaded on the server and **not** baked into the image — you push
the already-built local artifacts onto the volume once (step 3).

## 0. This release, in order

For an existing installation, start with the
[upgrade and rollback procedure](#deploying-the-current-upload-format).
The [architecture guide](docs/architecture.md#troubleshooting) covers selection,
session and lookup errors. The [synthetic quickstart](README.md#try-a-synthetic-query)
exercises a local query without an installation or personal genome.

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
| 5b | **Operator step before upload** — `python3 prepare_catalogs.py --skip-sites`. The `catalogs` phase of an upload only checks for the table. It cannot write `snpedia.db` | adds `genoset_attrs` to `snpedia.db` | seconds; reads `snpedia_pages` in the same file, no network. **Check `genoset_attrs` exists before shipping**: one seeded `snpedia.db` had every other table but this one, so `query_findings(genoset=…)` errored with "genoset table not built" and `query_findings()` silently returned no genoset findings at all. Deriving it on a copy and `mv`-ing the result in avoids writing the live file, which `derive_genosets` does with `journal_mode=OFF`. 284 genosets parsed, 262 with criteria |

**On the box, after the volume is seeded.**

| # | Step | Cost |
|---|---|---|
| 6 | **Operator step before upload** — stage sites and index as described in §3, or run `FREQ_ONLY=1 bash setup.sh` | the prepared 1000 Genomes sites file | ~1.4 GB download, 881 MB + 2.2 MB index. Uploads skip missing default sites and have no population frequencies. |
| 7 | `build_allele_freq.py --genome uploads/<id>/result.sqlite`, per genome | 4 to 5 minutes. The genome file grows by about 275 MB |
| 8 | `build_genome_summary.py --genome uploads/<id>/result.sqlite`, per genome | **not optional in practice**: without it `genome_summary` takes 20.7 s on a real genome, and `lineage` pays a bounded probe instead of the stored statistics. 29 s to run. The "well under a second" this used to claim did **not** hold on a deployed genome: with a valid cache (`meta.genome_summary_stats`, row_count matching `variants` exactly) the tool still answers in **2.8 s warm**, so the remaining cost is in the other sections, not the variant scan |
| 9 | **Operator step after the first upload** — prepare the [article catalog](#article-catalog-prepare-and-refresh), `data/pubmed.sqlite` and `data/fulltext/` | can take hours for a whole genome; several GB of metadata plus more than 100,000 full texts. Uploads never fetch articles. **Until this runs**, findings have no citation grades and `search_literature` is unavailable |

**Checks only real data can make.** Each of these found a defect during this
release, which is why they are listed rather than assumed.

1. **The serious-condition keyword check against the real `gwas.db`** — 143
   matches over the 4,750 strings available offline, all correct there.
2. **`clinical_variants` grades against the real ClinVar**, including that a
   condition naming a gated gene is withheld while its finding is kept.
3. **A clinician's eye on the CYP3A5 line.** Its comparator is the modal allele
   paired with itself, not the population-typical phenotype; it is the one gene
   whose behaviour the fix changed.
4. **`lineage()`'s four sections**, each with a result or the reason for none.
   With the finer-ancestry catalog in place `lineage()` answers in 2.2 s.
5. **The documented examples** in the docstrings, `skills/genoscope/SKILL.md`
   and `recipes.md`, run against the deployment.
6. **The callable-track scan time** for finer ancestry on a real genome: measured
   2026-12-14 at **~1 s** (975-1000 ms over two runs). The data document still
   records it as not measured.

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

# Resource-server side — point at our own URL
fly secrets set GENOSCOPE_OAUTH_ISSUER="$APP"
fly secrets set GENOSCOPE_OAUTH_JWKS_URL="$APP/.well-known/jwks.json"
fly secrets set GENOSCOPE_OAUTH_RESOURCE="$APP/mcp"
fly secrets set GENOSCOPE_ALLOWED_SUBJECTS=<you>     # = GENOSCOPE_AS_USERNAME

# Optional, used only when you prepare the article catalog (step 3).
fly secrets set NCBI_EMAIL=<email> NCBI_API_KEY=<key>
```

Only known apps can ask for access. Without a setting these are Claude and Claude Code
(`claude.ai`), ChatGPT and Codex (`chatgpt.com`) and Gemini
(`accountlinking.google.com`), on the web and on phones.
`GENOSCOPE_AS_CLIENT_ID_ALLOWLIST` replaces that list with your own comma-separated
hosts, and an empty value admits none. To admit another assistant, start its connection
once. The address bar of the refused sign-in shows its `client_id`. If you trust it, set
the list to that host and the ones above that you use.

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

- `fly.toml` enables `GENOSCOPE_AS_REFRESH_ENABLED=1`. The application
  defaults to off. Refresh-capable connectors should use `expires_in` to
  renew at `/token` before expiry and store the refresh credential securely.
  The pinned package returns the same static token even with
  `GENOSCOPE_AS_REFRESH_ROTATION=1`. Renewal does not extend its 30-day
  window. Sign in again after refresh expiry or an invalid grant.
- With refresh off, or for clients without a usable refresh token, repeat
  interactive authorization when access expires. Check **each** Claude,
  ChatGPT or other connector after upgrading. Reconnect if it cached the
  previous grant configuration. Update scripts using fixed bearers to
  obtain fresh credentials. An expired bearer yields HTTP 401.
- A bearer only reads: MCP, status and downloads. `/upload` and `/clean`
  answer it with HTTP 401. Scripts that upload must sign in at `/login` and
  send the session cookie, like the browser.
- **Upgrading from a release that accepted every app** (2026-12-13 until the
  allowlist returned): deploy, then replace
  `GENOSCOPE_AS_SIGNING_KEY` as described below. Tokens that other apps may
  have obtained in the meantime stay valid until the key changes.
- MCP session IDs and continuations cannot authenticate a request. When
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
genome's rsIDs). Prepare it on the server after the first upload
([article catalog](#article-catalog-prepare-and-refresh)).
The seeded `snpedia.db` / `litvar_rsid2pmid.sqlite` /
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

- Don't let your machine sleep mid-transfer. The Fly machine stops when it sees no web
  requests, even during a transfer. Keep it awake from a second terminal with
  `while curl -fsS -o /dev/null https://<app>.fly.dev/health; do sleep 60; done`.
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

### Article catalog: prepare and refresh

Titles, abstracts, citation grades and keyword search come from one article catalog that
all uploads share: `data/pubmed.sqlite` and the full texts in `data/fulltext/`. An upload
reads the catalog and never adds to it. It only lists the papers cited for its variants in
`uploads/<id>/pmids.tsv`. Fetch the articles for that list on the server while no upload is
running, and keep the machine awake as described under Resumability above.

```sh
python pmid_metadata.py uploads/<id>/pmids.tsv -o data/pubmed.new
python pmc_fulltext.py uploads/<id>/pmids.tsv --from-sqlite data/pubmed.new --outdir data/fulltext.new
mv data/fulltext data/fulltext.old      # only if there is an earlier catalog
mv data/fulltext.new data/fulltext
mv data/pubmed.new data/pubmed.sqlite
```

Then reconnect the assistant. Repeat these steps to pick up retractions and corrected
records. The new catalog replaces the old one, so pass the lists of all genomes whose
articles you want to keep. New papers first need rebuilt paper indexes
(`data/litvar_rsid2pmid.sqlite`, `data/snpedia_rsid2pmid.sqlite`) and a new upload to list them.

**What leaves the server:** the first command sends the PMIDs to NCBI PubMed. The second
sends PMIDs without a metadata record to the NCBI ID Converter and PMCIDs to PMC Open Access
on Amazon S3. These IDs reveal which variants the person carries. So does the catalog
itself, and it stays on the volume when upload jobs are cleared. Delete it separately.

## 4. End-to-end verify (spec §5.3)

```sh
fly status                                   # 1 machine, passing /health check
curl -fsS https://<app>.fly.dev/health       # 200 without auth
curl -s -o /dev/null -w '%{http_code}\n' https://<app>.fly.dev/upload   # 401 (no auth)
```

Then in a browser, log in at `/login`, upload a VCF and watch the job.
Verify that status is `done` and that the SQLite download and MCP results are
available. Check `/current` for `selection_state` and `active_job_id`. The
`job_id` field can point to an unfinished upload while MCP continues to serve
the previous activation. Direct mode overrides the registry.

The single-machine idle-stop settings in `fly.toml` supersede the
deployment spec's original always-on guidance. The app makes best-effort public
`/health` requests through the Fly proxy while annotation or a PRS refresh runs.
A stop or restart interrupts in-memory work. On restart, completed jobs recover
status and downloads from the volume. An interrupted annotation can appear in
the status UI as an error without downloads. Reprocess the original VCF and
any supplied coverage BED as a new job.

With an [article catalog](#article-catalog-prepare-and-refresh) in place,
verify ranked hits with `search_literature`.

### Rehearse locally before deployment

Run `python -m tests.check_image` from the candidate commit. The image check
uses fresh Docker volumes and synthetic fixtures. It checks the served commit
through `/health`, publishes a synthetic upload, restarts the container on the
same volume and checks that MCP still serves the published result. It also
interrupts a second upload before publication and checks recovery on restart.
The [candidate checks](tests/README.md#candidate-checks) include the Docker
rehearsal, the shuffled suite and the mutation checks.

## Deploying the current upload format

**Keep the old image, registry, reference, catalogs, configuration and
volume together as one rollback set. Keep the original single-sample VCFs
and their matching coverage BEDs. Work on private copies with traffic closed.**
The registry controls which upload MCP serves. Completed jobs can still be
downloaded by ID independently of selection. Keep jobs outside the serving
tree if their identity, ownership or release status is uncertain.

### Short path for one owner

This is enough if the app only holds your own uploads and you still have the original
VCF, with its coverage BED if you supplied one. It was rehearsed from `main` at `a1e56ba`
and back, in containers with synthetic data. Otherwise start with step 1 below.

1. Run `fly volumes snapshots create <volume id>` and note the image that is running.
2. Set the [list of admitted apps](#upgrading-clients-and-retiring-credentials) and
   [release](#releasing). The new version does not serve the old uploads and accepts no
   new ones. `/current` reports `migration_required`.
3. Set the old folder aside. The restart creates a new one.

   ```sh
   fly ssh console -C 'mv /data/uploads /data/uploads-before-upgrade'
   fly machine restart <id>
   ```
4. [Prepare the catalogs](#3-prepare-catalogs-and-control-outbound-access). PRS
   percentiles stay withheld until the reference distributions are rebuilt.
5. Sign in and upload the original VCF again. Then prepare the
   [article catalog](#article-catalog-prepare-and-refresh). Check the result before you
   delete the old folder.

To go back, swap the two folders again and release the previous image.

### 1. Freeze and inventory

1. Unset `DEPLOY_ON_MERGE` and wait for queued and running releases. Stop
   admission, drain workers, refreshes and exports, then stop all writers.
   Record the running image ID or immutable registry digest, commit, settings,
   secrets **references**, volume identity, selected subject and known calls
   from the old installation. Include direct database and catalog overrides.
   Save the old `/current`, per-job status, download hashes and availability,
   summary counts, known calls by coordinate and by ID, score evidence,
   percentiles and discovery grades. Record filters and reference population.
   Separate the active ID from the last submission and retained jobs.
   Protect these records, inventories, logs, backups and exports as sensitive.
2. Take a consistent offline snapshot of the **whole** tree including hidden
   files, locks and SQLite sidecars. Keep the original read-only. Test the
   old image against its own isolated restore before proceeding. Never attach
   old selectors to mixed or upgraded data. If a journal, WAL or SHM remains,
   preserve it and use SQLite recovery and checkpointing on a separate repair
   copy with the old software. Do not remove sidecars to pass the check.
3. From a separate checkout with candidate dependencies, run the following
   twice on a stopped, read-only mount of the standalone data. Keep the two
   new private reports inside operator-controlled storage **outside** that
   mount. The command creates each file exclusively with mode 0600. Only
   aggregate counts leave this boundary. Set the destination to the existing filesystem
   for copies. Supply scratch and concurrent download estimates as described
   below. For direct mode add `--direct path/under/root.sqlite`. For each
   intended rebuild add `--reprocess JOB_ID provided` or `--reprocess JOB_ID none`
   according to the original coverage record. Missing, empty or ambiguous
   source files for those jobs block the command.

   ```sh
   set -eu
   umask 077
   for n in 1 2; do
     python -B -m tests.rehearse_migration inventory "$SOURCE" \
       --destination "$DEST" --scratch-bytes "$SCRATCH" --transfers "$CONCURRENT" \
       --private-report "$REPORTS/inventory-$n.json"
   done
   cmp "$REPORTS/inventory-1.json" "$REPORTS/inventory-2.json"
   ```

   If a command fails or the reports differ, keep service closed. Inspect the
   stopped copy and capacity privately before retrying with new report names.
   The report counts each job and the requested direct path separately. Inspect
   retained standalone SQLite exports on controlled copies with `--direct` too.
   Record external exports, client-held pages and prior answers separately.

   Review every job, input and coverage hash, row count, build, coverage
   source and revision, publication ID, registry generation and catalog versions.
   Include every direct installation, even when uploads also exist. Verify
   its source and coverage separately if stored elsewhere. Compare `reference`
   with the approved FASTA, dbSNP, sites and index hashes. The annotation
   `rsid_bundle` identifies the files at ingest by filesystem metadata. It
   cannot replace those hashes or establish the release on its own. The
   manifest covers relative names and file SHA-256s. It rejects symlinks,
   so inventory the actual volume root, e.g. `/data`, outside the app's
   symlink tree. Include external inputs and catalogs separately. Record
   upstream releases alongside checksums when SQLite has no version stamp.
   Check source hashes against independent upload records. A successful
   scan alone cannot establish consent, identity or compatibility. Compare
   `summary_version`, `summary_current`, `score_signatures` and `score_revision`
   with `target_versions`. A null revision means the scan could not prove
   completeness against the local `data/prs.db`. Check catalog overrides on
   the final filesystem. File copies can change the catalog signature.
4. Reserve at least **two additional full copies** (isolated rollback and
   candidate), plus scratch and one `page_count × page_size` copy per concurrent
   SQLite transfer, including resumes. The command uses the largest current
   genome for each transfer. Include projected growth of those exports,
   extra restores, catalog builds, new jobs, temporary outputs, journals,
   writes and WAL retained during backups, allocation overhead and a safety
   margin in `SCRATCH` (bytes). Check space and inodes per filesystem, quotas
   and snapshot growth separately. Unlinked transfers consume space until
   close. On any shortfall, stop and provision more space before copying.
   Verify each copy's manifest before changing it.

### 2. Choose the recovery path on the candidate copy

Run commands as the app user on the final candidate filesystem with write
access to working directories and SQLite sidecars. Check ownership inside
restored job directories. The entrypoint only changes the owner of the
top-level uploads directory. Unset `GENOME_DB`
for upload mode. Run one path at a time, keeping the service isolated.
Never infer selection from timestamps, directory order or `.last-upload`.

**Contain historical coverage first.** Earlier releases accepted a supplied
callable interval at zero depth and could also classify zero as callable
under a zero threshold. Missing variants could acquire false reference
support, changing summaries, traits, lineage, PRS ranks or PGx results.
A passing cache signature, integrity check or successful prior download
cannot rule this out. Review each private `decision` before using any result.

| Decision | Required action |
| --- | --- |
| `affected` | At least one stored callable interval has numeric depth zero. Isolate the whole job and derived results, including exports. Request the verified original VCF and corrected coverage from the owner. Never guess whether to erase the depth or change its status. |
| `unknown` | The scan cannot clear the result or its embedded scores. Keep it isolated. Resolve incomplete copies, schema, missing stamps and invalid values. A stale cache alone can be rebuilt on a separate copy after independently verifying the genome, inputs and coverage. Repeat inventory before use. |
| `clean` | This check found no contradictory evidence. Continue all identity, consent, originality, publication and catalog checks below. A status-only interval with NULL mean, a positive supplied mean or a genuinely trackless result can pass this check. |

A new coverage import records its source and revision in a one-row
`coverage_witness` table. Three SQLite triggers tied to that revision
clear the row on any interval insert, update or deletion. A missing row,
mismatched trigger or incomplete restore blocks the result even if the
score cache looks current. Missing coverage tables alongside a surviving
witness, coverage stamp or track-dependent score count also require
isolation. Never drop the cache or recreate triggers to clear a hold.
A BED alone cannot recover lost FILTER exclusions. Re-ingest the verified
original VCF and the confirmed coverage input as a new job.

This check detects ordinary SQLite mutations. A logical restore can insert
an incomplete set of rows before restoring matching triggers and metadata.
Older imports lack this protection and a total loss of evidence can look
like a trackless import. Before opening or rescoring restored results,
compare the standalone SQLite backup with its separately retained protected
manifest and verify the input records. Keep unverifiable copies isolated.
A successful first rescore of a verified legacy track installs a new
coverage revision and triggers in the score transaction. This only records
the rows present at that point.

Stop readers and writers. On each working and rollback copy move every held
job, its logs, exports and sidecars outside **all** serving roots before
startup. Remove any override that points at held material. A job that is
inactive or unselected can still be addressed by ID. If the selected subject
is held, keep traffic closed. Explicitly activate a separately verified
neighbor only when it is the intended subject. Preserve the private manifest,
prior IDs and reasons. Downloads and responses already delivered cannot be
revoked. Identify affected recipients through controlled records and arrange
review and replacement through the operator. Never reuse an old session or
continuation as evidence of recovery.

Re-ingest verified inputs as a new job on the isolated installation.
Require new publication and coverage revisions and a fresh score revision
where applicable. Compare the missing and observed sites,
trait and model evidence, PGx counts, raw scores and ranks, summary and
standalone exports. After an interrupted rebuild retain the prior verified
selection, isolate the incomplete copy and restart deliberately. Re-inventory
and follow the switch checks below. Missing originals remain held.

**Check provenance before publication state.** Apply these rules to active,
retained and direct databases, including any job chosen for rollback.

- Require exactly one storage build identifying GRCh37. Never rewrite a
  build to pass validation. For another assembly obtain compatible originals.
  A GRCh38 coordinate query with a validated liftover chain is still supported.
- Reprocess any upload from before strict REF validation and allele-specific
  dbSNP annotation, even if marked or bound. A null `rsid_bundle`, uncertain
  reference or missing evidence of how the database was produced also requires
  reprocessing. `matched_rows` counts rows with usable catalog matches. A
  submitted ID is provenance only. Never copy IDs into match fields or add
  verification metadata to an old database.
- Without verified originals, preserve the old job for recovery outside
  `uploads/`, `GENOME_DB` and literature overrides. Keep interpretations and
  downloads unavailable. Hold the affected installation if the selected
  subject cannot be rebuilt safely. Recover the original VCF and any supplied
  BED from the owner through the approved private channel. Never substitute
  estimated intervals, an annotated export or a new ID stamp.

Use the following table only after these checks.

| Inventory | Action |
| --- | --- |
| Empty or deliberately cleared | Keep it empty until an intended new upload. |
| Positive `meta.published_ns`, no publication ID or binding | Keep legacy adoption suspended for unverified uploads. Reprocess originals. A marker alone proves neither build nor annotation. |
| Compatible completed result | Check the bound job and publication ID against the saved record. A copied registry may point to a different inode. After comparison explicitly activate the selected ID on the final volume when required. |
| Missing, invalid or nonpositive marker, incompatible schema, interrupted or `pending` job | Never adopt, stamp or edit it into service. Reprocess the original inputs as a new job. If inputs are missing, recover verified originals first or keep that result unavailable. |
| Mixed jobs, missing registry with `.registry-created`, damaged registry, mismatch or ambiguous identity | Stop admission. Preserve the evidence. Establish the intended selection from independent records. Resolve busy databases under the existing lock first. Recover a verified copy or explicitly activate the verified ID. Withhold service if identity cannot be proved. |

Compare the subject, expected variant count, known genotypes and GRCh37
reference against trusted records before acting. Check `PRAGMA integrity_check`,
the complete uploader schema and any `callable_regions_meta` source and
revision. A nearby BED cannot establish coverage provenance.

A populated pre-registry tree can reject new submissions. If there is no
verified target, start with a **fresh empty uploads directory** on another
working copy, keeping the old tree intact outside serving paths. Prepare the
catalogs below first. Submit each original VCF and matching BED via authenticated
`/upload`. Require GRCh37, chr naming, declared chr1 length 249250621 and
contig declarations matching the indexed FASTA and normalized dbSNP bundle.
Obtain compatible originals if needed. Record the old-to-new job mapping and
verify optional demographics. A REF mismatch must end in error with no
downloads and no selection change. Recover corrected source data from the
owner. Never force normalization through the error. The worker activates
each completed upload on this isolated copy. Check each result while
selected. Leave the live installation untouched until step 4. Recheck the
mapping and active ID on reruns to avoid duplicate submissions.

**Direct installations.** `GENOME_DB` overrides the registry. A direct
database needs the complete uploader schema and exactly one nonempty
`meta.build` identifying GRCh37 (`hg19`, `b37` and `37` also work). Reprocess
missing, unknown or incompatible builds via the isolated uploader. Verify the
result, then change the override to its new path while stopped, or atomically
replace a standalone database after draining clients and writers. Never
rewrite a subject in place. Keep the old path and database for rollback.
In-place PRS refresh is supported for a verified database on the working copy.

### 3. Prepare catalogs and control outbound access

- Seed frequency sites and index before uploads (§3). The uploader passes
  `--skip-sites`. It never fetches missing sites.
- For catalogs built with coordinate fallback or partial files, import
  complete GRCh37-harmonised PGS files into a fresh database with
  `build_prs_models.py`, preserving the category map. Check skipped scores
  and dropped rows. Use the original imports when the prior catalog has no
  verified source digests.
- Import the PGS files again for catalogs built before scoring version 6.
  Rows with a dominant, recessive or interaction weight are now left out, and
  the catalog did not record these flags. Use a fresh database or `--force`.
  `--incremental` skips scores that are already present.
- The shared panel scoring version is **6**. Rebuild older or changed
  reference distributions on a catalog copy using the panel procedure
  below with `--force --fill-eaf` and the correct population. Never just
  edit the stamp. Old distributions withhold percentiles even after genome
  refresh. Genome coverage version **6** requires a new precompute even
  with current panel distributions. After final catalog installation and
  frequency updates, run the following for each verified result, including
  retained and direct results. Replace the PRS path for an override.

  ```sh
  python build_prs_precomputed.py --genome "$GENOME" --prs data/prs.db --if-stale
  python build_genome_summary.py --genome "$GENOME"
  ```

  Require a complete `prs_precompute_meta` revision shared by every row,
  matching coverage revision, current catalog signature and all score IDs.
  A stale row blocks the cache during refresh. SQLite downloads containing
  earlier coverage versions or unverifiable score rows stay unavailable
  until their cache is rebuilt. Check for a fresh revision
  and current v4 summary in a second stopped inventory. The v3 summary
  counted unverified IDs. Regenerate summaries after any input change.
  A successful cache rebuild cannot validate the original upload.
- Run `python build_snpedia_db.py -o COPY` on a copy of `data/snpedia.db` and
  install the copy while the server is stopped. Earlier versions filed pages
  under a 23andMe ID as the rsID with the same digits, which can show a carrier
  of that rsID a foreign finding. The run derives genotypes, genosets and
  population frequencies again from the stored pages, including the strand and
  missing-cell corrections. It needs no dump. LD blocks and genes stay.
- [Prepare the article catalog](#article-catalog-prepare-and-refresh) again,
  including an explicit `PUBMED_DB` mirror. Earlier versions could store the
  PMCID or DOI of a cited work, so the wrong text was shown.
- If an LD map has duplicate population spellings, reload it
  once from the authoritative BED, e.g.
  `python build_ld_blocks.py eur_ld_blocks.bed --snpedia data/snpedia.db --population EUR`.
- Uploads read only the prepared catalogs and contact no literature service.
  Earlier releases offered `remote_dbsnp`, `remote_metadata` and
  `remote_fulltext` as form fields. `/upload` now refuses them with HTTP 400,
  so remove them from scripts. Interrupted uploads need a new submission.
  Configured keep-awake health requests are separate. If enabled, set
  `GENOSCOPE_KEEPAWAKE_INTERVAL` to a finite positive number of seconds
  or leave it unset. An invalid interval blocks startup and admission.

The local paper indexes generate `pmids.tsv`. Check stage outcomes and counts.
When identity, reference or literature inputs change, quarantine the entire
old job and regenerate its outputs through a fresh upload. Never carry
forward a PMID list, article database, archive, manifest or proof.
Job-local PMID lists, PubMed databases, full-text manifests and archives need
valid `meta.literature_v1` completion proof. Adoption or reactivation cannot
recreate it. Inode, size or ctime changes can invalidate it. Reprocess on the
final volume to restore those outputs. Verify current evidence and MeSH
columns. Explicit shared mirrors outside uploads remain independent.

### 4. Verify, switch and roll back

Prepare a private difference report before final activation. Record each
old and replacement ID, previous and current counts, rows, downloads,
score and grade changes, the reason and reviewer. Stop on any unexplained
difference. In particular, check the following.

- Look up a known allele by native coordinate and ID. Check submitted IDs
  separately from catalog matches and compare the regenerated PMID inputs.
- Compare `polygenic_scores` at default and full coverage, `genome_summary`
  counts and `discover(lens="polygenic_extremes")` with the same population.
  Use `min_coverage=1` for the full-coverage comparison. Record raw scores,
  observed and supplied reference counts, and `rank_withheld_reason` from
  the default call. Expect sparse uploads to lose unsupported ranks and
  graded findings under the [shared score rule](docs/architecture.md#decision-map).

1. Before opening traffic, check `/health` commit, auth, `/current`, subject,
   variant count and known calls, filtered sites, coverage source and revision,
   summary row count, frequencies, fresh scores and expected percentile
   availability. Check status and download rights for **all** retained jobs.
   Reopen the downloaded SQLite file alone, run `PRAGMA integrity_check` and
   compare publication identity and data. For resume, send the strong ETag
   as `If-Range`. Append only on a matching 206. Replace partial files on 200.
   Resolve 507 space or 503 preparation errors before retrying.
2. After every comparison passes, drain writers on the isolated installation.
   Select the intended bound job explicitly with
   `python -m mcp_server.publication activate "$JOB_ID" --uploads /data/uploads`
   or set the verified direct override while stopped. Restart and repeat
   checks. If a switch fails or its reply is lost, inspect
   the actual registry and result before retrying. The pointer may already
   have committed. A completed file alone does not prove selection. Keep
   traffic closed on uncertainty. After an interruption before publication,
   expect an error with no downloads and the previous generation still
   selected. After a durable switch but before acknowledgment, expect the
   new job to recover as done and selected. Check `active_job_id` separately
   from the `job_id` bookmark. For a selection-only rollback use
   `python -m mcp_server.publication rollback "$PREVIOUS_ID" --uploads /data/uploads`
   with a verified bound job.
3. Switch traffic only to the verified image and matching volume. Require
   fresh MCP sessions after any switch, replacement, clear or rollback.
   On `reconnect_required`, reinitialize and restart at page one. Follow
   `more_results` exactly, including filters, page size, offset and any
   continuation. On `invalid_continuation`, discard prior pages and restart.
   Use `genome_summary` for demographics. Check connector renewal and log
   retention in §2. Discard old tokens even when result counts look unchanged.
   Reload cached connector instructions and prompts. Check their text with
   the [host guidance regression](tests/README.md#host-guidance).
   Notify affected owners through their established private channel. Identify
   superseded results and downloads, explain which calls were observed,
   inferred or withheld and why, and describe how to reconnect, repeat the
   query and obtain replacement downloads. Explain when verified coverage
   would help. Follow the [O14 client guidance](specs/original-feel/decisions.md)
   for health or medication decisions and direct owners to a qualified
   clinician for confirmation. Record notice delivery and unresolved holds.
4. For a release rollback, keep releases paused, stop traffic and writers,
   preserve the failed candidate and reconcile any post-cutover submissions.
   Restore the **previous image and its own pre-upgrade volume**, catalogs
   and settings together on an isolated copy. Older readers lack the coverage
   guard. Before starting them, verify that held material is outside every
   serving path, including legacy jobs and stale direct overrides. Prove a
   clean neighbor is readable and held downloads are unavailable on the
   rollback copy. A previous release that can rediscover a held result
   must remain offline. Preserve credential retirements. Verify the saved
   commit, selected subject, calls, counts, coverage, scores and downloads
   before reopening. Record recovery time and peak disk consumption. Resolve
   queued deployment intent before resuming automation. A byte copy can
   need explicit reactivation under the old software because inodes changed.
   On versions with literature proofs the original may still serve PMIDs
   while its copy correctly returns 404, even after reactivation. Check the
   original manifest and proof separately. Preserve that set and leave
   copied artifacts unavailable. Restore the intact matched volume or
   reprocess verified originals on a separate working copy. Never edit file
   signatures or reuse old proofs. Older software can offer files without proofs. Keep unverifiable features isolated through
   rollback and notify affected owners of any continued loss of access.

### Disposable upgrade exercise

From a clean checkout run
`python -m unittest -v tests.test_migration tests.test_optional_outputs`.
With two locally built tracked-archive images, use their full local
`sha256:…` IDs and full source commits. The runner archives probes from HEAD,
uses disposable keys and Docker with networking disabled, creates a
two-subject fixture, exercises two fresh copies and runs the previous image
on a separate rollback clone. Run once for a pre-registry image and once
for a previous registry-based image. To reuse a retained **synthetic**
two-subject fixture from this exercise, append
`--volume "$FIXTURE" --sha256 "$MANIFEST"`. Never pass production data.

```sh
python -m tests.rehearse_migration rehearse "$OLD_IMAGE" "$NEW_IMAGE" \
  --old-commit "$OLD_SHA" --candidate-commit "$NEW_SHA"
```

Keep the printed rollback volume ID, manifest hash and old image together.
Check the source digest before and after the exercise. Require the supplied
coverage control to keep its rank and the sparse result to lose its
unsupported rank, grade and unverified ID link. The runner kills the service
before and after publication and checks restart, stale rows, downloads and
reconnection. Record elapsed times and allocated bytes at each checkpoint.
These small synthetic checkpoints exclude transient peaks and image layers.
Measure peak space on a representative isolated restore separately. This
exercise never rebuilds a real reference panel.

## PRS catalog rollout (prs-scoring spec)

Use the [score eligibility check](tests/README.md#score-eligibility) for
formula or cache changes on a prepared checkout. The separate
[scored-upload benchmark](tests/README.md#score-enabled-upload-benchmark)
measures the synthetic upload, refresh and restart workload under a memory cap.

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
error using the steps below. One refresh took 112 minutes for about 2,700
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
   the database and its directory. Selection remains blocked while the active
   result cannot be verified. Once the writer has finished, restart the app or retry the published job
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

During upload or refresh, the app holds one request to
`https://$FLY_APP_NAME.fly.dev/health` open, so Fly's idle check sees traffic
even after the browser is closed. If the request drops, the app opens a new
one after `GENOSCOPE_KEEPAWAKE_INTERVAL` seconds (default 5). Override the URL with `GENOSCOPE_KEEPAWAKE_URL`. A restart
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

Code whose scoring version doesn't match prs.db's
stamp **withholds percentiles** (`reference_distribution_outdated` caveat) instead of
serving miscalibrated ones. Raw scores keep working once the automatic refresh has
run. Never use an incremental precompute that reuses old rows (the old off-repo
`/data/build_inc.py` on genoscope-rz): it would bypass the scoring-version check.

## 5. Connect (spec §5.4)

Add `https://<app>.fly.dev/mcp` as a connector — Claude Code first, then
claude.ai web, ChatGPT (Developer Mode), Gemini CLI.

## Releasing

[Deploy](.github/workflows/deploy.yml) builds and releases the tip of `main`, once the
[tests](.github/workflows/tests.yml) of exactly this commit have passed. On `main` they
include the image check, the shuffled suite and the security advisories. One release
runs at a time. The workflow needs the repository secret `FLY_API_TOKEN` from
`fly tokens create deploy`.

1. Check `/status/<job_id>` and `prs_refresh.log` of the last upload. A release restarts
   the server and interrupts a running annotation or score refresh.
2. If the release changes the upload format or the catalogs, follow the
   [upgrade procedure](#deploying-the-current-upload-format). The first release of this
   format needs it, or its [short path](#short-path-for-one-owner), and the
   [list of admitted apps](#upgrading-clients-and-retiring-credentials) as well.
3. Open Actions, Deploy and Run workflow on GitHub, or run `gh workflow run deploy.yml`.
4. Compare `commit` from `https://<app>.fly.dev/health` with the tip of `main` and run
   the [end-to-end check](#4-end-to-end-verify-spec-53).

A merge alone releases nothing. After the migration you can set the repository variable
`DEPLOY_ON_MERGE` to `true`. Every merge is then released as soon as its tests pass.
Unset it before you merge a change that needs a migration.

The workflow releases the app in `fly.toml`, `genoscope-rz`. It never releases
`genoscope-cz` or `genoscope-kamil`. Release those by hand from a clean checkout of the
tested commit, with `fly.cz.toml` or `fly.kamil.toml` as the config:
`fly deploy --config fly.cz.toml --build-arg GIT_COMMIT_SHA=$(git rev-parse HEAD)`.

To go back, restore the previous image together with its own volume
([step 4](#4-verify-switch-and-roll-back)). Reverting the code alone does not undo a
migration.

### Collect offline drill and measurement receipts

This stricter rehearsal of one frozen commit is optional. A release does not wait for it.

Use a clean checkout of the frozen commit F and separate, protected
collection storage outside the checkout. The release reviewer records the
exact F, one unique drill attempt ID, approved image IDs, profile baselines,
runner reservation ID and the hashes at their sources. Only trusted
collectors write receipts. A digest copied from an incoming bundle cannot
authenticate it. Keep the two original synthetic rollback sets, the retained
candidate and their build records through review. Never supply real data.

For this rehearsal use the approved offline build kit. Keep its verified
`deps.json` and the single tracked-archive build's `build.json` with the
original and offline Dockerfiles. The kit verifies the cached dependency
layers and the unchanged requirement files and recipe prefix. Pin both
JSON files in the protected record when accepting them. Build once. Reuse
the full local ID throughout. In the tested containerd store this names
an OCI index. The receipt writer verifies the exact saved index, unique
Linux amd64 manifest, config, commit, stored layers and uncompressed
layer hashes. It records Python and native versions and binds the probe
archive and tracked `fly.toml`. A registry transfer or alternate deployment
configuration would need its own evidence.

For **DRILL**, set absolute `EVIDENCE` and `SCRATCH` directories, private
to this run, with sufficient disk for image archives and the active copies.
Set `PINS` to an independently protected, initially empty receipt list.
Use shell error checking throughout. The following assumes the approved
build and dependency JSON files have been placed in `EVIDENCE`, with
their original source hashes already in `PINS`. Use `sha256sum` with bare
filenames inside the producing directory at collection time. Record exactly
one line per required file, as lowercase hex, two spaces and the filename.

```bash
set -euo pipefail
umask 077
test "$(git rev-parse HEAD)" = "$F"
test -z "$(git status --porcelain)"
python -m tests.check_image --image-id "$NEW_IMAGE" --scratch "$SCRATCH" \
  --run-id "$DRILL_ID" --receipt "$EVIDENCE/image.json"
(cd "$EVIDENCE" && sha256sum image.json) >> "$PINS"

rollback_drill() {
  local name=$1 old_commit=$2 old_image=$3
  python -m tests.rehearse_migration rehearse "$old_image" "$NEW_IMAGE" \
    --old-commit "$old_commit" --candidate-commit "$F" --scratch "$SCRATCH" \
    --run-id "$DRILL_ID" --receipt "$EVIDENCE/$name.json"
  (cd "$EVIDENCE" && sha256sum "$name.json") >> "$PINS"
}
rollback_drill pre-registry 12ce32d1d9d02051c576012bdd353cfd964ad151 "$PRE_IMAGE"
rollback_drill registry 9d60ca798baefa5eb9594aa99b7dbb53e2ee6ed5 "$REGISTRY_IMAGE"
```

For the five-project follow-on, also run the same function for the verified
baseline image. Keep the two original receipts and record the third one
separately. Set `BASELINE_IMAGE` to the approved immutable image ID for this
revision before running the command.

```bash
rollback_drill baseline 381e361ec917d344ef596d3d1e3cf63cc741a610 "$BASELINE_IMAGE"
```

The optional scratch flag creates a new local bind-backed anonymous volume
per use. Only disposable working copies are removed. Retain the printed
source volume and its backing directory together. Reuse only a known
synthetic source via the documented volume and SHA-256 pair. The two
forward runs and rollback use separate clones. On the restore clone the
exercise treats B as withdrawn, moves it out of uploads before starting
the old reader, verifies A and checks that B's downloads remain denied.
Record peak disk separately from the point samples.

For **LOAD**, use the same clean F, dedicated runner and
[scale protocol](specs/plans/evidence-and-operations.plan.md#scale-protocol).
For each primary block, independently review and pin the prepare file
before measuring. Keep the report bytes unchanged and pin them when the
runner finishes. Use the same `PINS` collection or combine the independently
protected receipt lines under review. Never replace a failed primary
block with a reverse or diagnostic block.

```bash
scored_block() {
  local name=$1 baseline=$2 profile=$3
  local options=(--scratch "$PRS_SCRATCH" --cpus "$CPUS" --runner-id "$RUNNER_ID"
                 --baseline "$baseline" --candidate "$F" --case "$profile" --pairs 5)
  python -m tests.check_prs_scale "${options[@]}" --prepare > "$EVIDENCE/$name.expected.json"
  (cd "$EVIDENCE" && sha256sum "$name.expected.json") >> "$PINS"
  python -m tests.check_prs_scale "${options[@]}" > "$EVIDENCE/$name.jsonl"
  (cd "$EVIDENCE" && sha256sum "$name.jsonl") >> "$PINS"
}
scored_block historical-4m 65d5c7f9f3b45e3678af89d946da6cb104056c70 4m
scored_block fragmented-4m a55072c1d66e4bfdfee66df83fff086ae36ceb49 4m-fragmented
scored_block model-mix-4m a55072c1d66e4bfdfee66df83fff086ae36ceb49 4m-model-mix
```

For **DECIDE**, use the independently retained SHA-256 of the completed
11-line list from the reviewer. Run in a clean full-history checkout at F.

```bash
python -m tests.check_release --candidate "$F" --image-id "$NEW_IMAGE" \
  --run-id "$DRILL_ID" --runner-id "$RUNNER_ID" --evidence "$EVIDENCE" \
  --pins "$PINS" --pins-sha256 "$APPROVED_PINS_SHA256"
```

Exit 1 rejects missing, mismatched or invalid evidence. A matched result
with scored timing warnings exits 2 and lists the holds. Preserve the
primary observations, repeat flagged blocks in reverse order, collect GC
diagnostics and record the workload, absolute latency, variance or owner
decision separately. Exit 0 means these local records match without
scored warnings. Independently check the lightweight runs, ancestry,
host capacity and any unresolved warnings. The command releases nothing, so
it reports `promotion: held` for all outcomes. It cannot verify origin,
custody, provider state or approval on its own.

### Private smoke

Keep traffic closed and verify the volume and running machine independently.
The existing public `/health` fields remain liveness hints. On the exact
instance use the reviewed `tests.image_service.private_smoke` client with
a fresh, redirect-free `tests.service_client.client` to loopback and an
approved short-lived bearer supplied privately in memory. Keep proxy
forwarding, browser cookies, usage argument logging and public ingress
off. Never print the token, subject, expected calls, report bodies or
exceptions containing them. Do not copy signing keys to a probe. Disposable
signing keys in the image tests are exclusively for synthetic use.

The verifier first requires anonymous denial for `/current`, MCP and
`/release-readiness`. The latter accepts authenticated loopback bearer
requests only. It samples reference and upload capacity by briefly taking
an intake lease, without submitting a job. Pass the approved full commit,
`uploads=True` wherever intake is enabled and one independently prepared
expectation. In Python compute each identity as
`hashlib.sha256(json.dumps(fields).encode()).hexdigest()`.

| mode | job and identity fields | known |
|---|---|---|
| `active` | Selected job ID and `[job, publication_id, generation]` from the approved activation record | `(verified_rsid, ref, alt, gt)` |
| `direct` | Job `None` and `[GENOME_DB, st_dev, st_ino, st_size, st_mtime_ns]` for the verified override inside the mount | Same call tuple |
| `empty` | Job and identity both `None` | `None` requires a structured no-genome result |

The verifier compares both snapshots around a fresh read-only MCP session.
The metadata identity is supplemental to the protected volume inventory.
Stop on any drift, authentication failure, held selection or unexpected
result. Reconnect and repeat all checks on any replacement or rollback.
For old images without this endpoint use their authenticated selection,
known read and saved inventory on an isolated clone. Leave admission
closed on software without the required safety checks.

## Notes

- **Selection** persists in `uploads/.active.json` with a separate
  `.registry-created` marker. Keep both in backups. A new successful upload
  changes the selection atomically. Legacy jobs require deliberate migration.
- **Retention:** `uploads/` (per-job genomes, full-text bundles from earlier releases) can
  reach tens of GB; the 80 GB volume has headroom but isn't unbounded — prune old job dirs
  under `/data/uploads/` only after verifying active selection, backup and retention obligations.
  The [article catalog](#article-catalog-prepare-and-refresh) is outside `uploads/`.
- **Reference auto-download is preflighted off:** `webapp.py` fails a job fast if
  the dbSNP cache is missing rather than triggering the multi-hour download, so a
  missing seed surfaces immediately instead of hanging a request.
