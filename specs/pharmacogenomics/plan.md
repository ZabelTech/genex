# Plan: `pharmacogenomics(gene=None)` (stream S3)

Implements `specs/pharmacogenomics/spec.md` exactly; binding inputs `decisions.md` (D1-D16, D16 overrides
the spec's "any missing site fails the build") and `brief.md`. Repo rules from `CLAUDE.md` apply: surgical
changes (rule 3), read helpers before reuse (rule 7), tests state why (rule 8), checkpoint after each
step (rule 9), no silent skips (rule 11). Python: `/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python`
(call it `$PY` below). No git push/PR/deploy; never touch `/home/robert/genex`.

## Approach

Three deliverables built in dependency order: (1) the pure, offline-testable core in `mcp_server/pgx.py`
(bundle loader and validator, `canonical_score`, minimal-form trimming, site resolution, diplotype
enumeration, phenotype/drug logic, DPYD / SLCO1B1 / single-variant paths, confidence, caveats, models, tool);
(2) `build_pgx_data.py`, which imports `canonical_score` and the trimming function from `pgx.py` so
build and run time cannot drift; (3) the real build run producing the checked-in `pgx_panel.json`, after
which the real-bundle tests are pinned.

Order choice: the core is written first against a small test-local bundle (a dict in the test file that
passes the real loader), so logic is green before any network run. The real bundle then replaces it for the
spec-required real-bundle tests. The toy bundle is scaffolding only: after step 8 every behaviour test of spec Tests 1-14 runs against the
real bundle (step 9 migrates them). Rejected: generating the bundle first and writing logic against it
(blocks all logic work on network availability and on CPIC/PharmCAT version skew); rejected: deriving
definitions from PharmCAT's translation JSON (D1, MPL-2.0 derivation).

`pgx.py` imports the existing helpers from `mcp_server/tools.py` (`tool_guard`, `_gt_alleles`,
`_low_confidence`, `_looks_like_wgs`, `_callable_status`, `_has_table`, `_has_columns`, `_norm_chrom`) plus
`config`, `errors`, `schemas.Capped/ErrorOut`. All verified to exist (tools.py lines 49, 100, 117, 185, 190,
305, 2627, 3272). `tools.py` does not import `pgx`, and `server.py` imports `tools` before `pgx`, so there
is no cycle; no `tools.py` edit is expected (if one becomes necessary, say so in the hand-back).
`_callable_status(conn, sites)` takes `(chrom, pos)` pairs and compares `chrom=?` against the stored
string, so the resolver calls it once per candidate chrom spelling (`bare`, then `chr`+bare), passing one
site at a time.

## Steps

Each step ends green on `$PY -m unittest tests.test_pharmacogenomics` (and `GENOSCOPE_USAGE_LOG=off`)
before moving on; the full suite runs at steps 9 and 12.

### 1. `mcp_server/pgx.py` foundations (no tool yet)
- Constants: `PANEL_PATH` (next to the module, overridable in tests like `tools._PANEL_PATH`),
  `SUPPORTED_DIPLOTYPE_GENES` (D9 order), `SINGLE_VARIANT_GENES`, `NOT_CALLABLE` (CYP2D6, G6PD, HLA-A,
  HLA-B, MT-RNR1, CFTR, RYR1, CACNA1S, NAT2, CYP2B6, IFNL3 with the spec's reasons), `PHENOTYPE_ORDER`
  (spec "Phenotype range"), `MAX_DIPLOTYPES = 20`, `SCHEMA_VERSION = 1`.
- `canonical_score(value)` (Decimal normalised, `.0` appended when integral; `"n/a"` passes through),
  `trim_min(ref, alt)` (strip shared suffix keeping one base each; used identically by the build),
  `expand_wildcard(def)` (`A|G` to set).
- `class PgxBundleUnavailable(GenoscopeError)` with `error_type = "not_available"`.
- `load_bundle(path)` returning a `Bundle` object (genes dict, dropped-gene reasons, header); never raises
  at import; fatal conditions (missing, unreadable, not JSON, wrong shape, newer `schema_version`, no genes)
  raise `PgxBundleUnavailable` only when a tool call asks for it; per-gene validation drops and records a
  reason (every rule in spec "Validation at load"; explicit `null` phenotype accepted, absent key rejected).
  Resolve sparse allele `defs` to dense tables at load (reference allele already dense). Cache by
  `(path, mtime)`; tests reset the cache.
- Check: unit tests for `canonical_score` (`1`, `1.00`, `"1.0"` to `"1.0"`; `0.50` to `"0.5"`), `trim_min`
  (UGT1A1 `CAT>CATAT` to `C>CAT`; deletion unchanged; SNV unchanged), loader (missing / bad JSON / wrong
  shape / newer schema / malformed gene dropped with reason).

### 2. Site resolution (`pgx.py`)
- `resolve_site(conn, site, ctx)` implementing spec "Site resolution": fetch rows with
  `chrom IN (bare, 'chr'+bare) AND pos=?`; select `dp`/`gq` as NULL when `_has_columns` says absent;
  classify each row by rules a-f (placeholder ALTs `.`, `<NON_REF>`, `<*>`; ignore rows belonging to
  other bundle sites at the same chrom/pos, which needs a per-gene `(chrom,pos) -> sites` index built at
  load); apply precedence (ref_mismatch > unexpected_allele > match); combine copies per **site allele**
  across rows (`_gt_alleles` result of length != 2 or `None` gives `no_call`; more than two non-ref
  copies gives `conflicting`); no-row path: `callable_regions` track via `_callable_status` (measured /
  not_covered), else non-WGS gives `not_covered`, WGS-like (`_looks_like_wgs`, evaluated once per call
  into `ctx`) gives `assumed_reference`. Quality: `_low_confidence`, any matching row low makes the site
  low; repeat sites always `low_confidence` when measured. `ref_mismatch` logged once per site per process
  via a module-level set (precedent `_REF_MISMATCH_LOGGED`, logger `genoscope.pgx`).
- Output: `SiteCall(site, genotype=(a,b)|None, call, quality)`; `undetermined` property.
- Genome fixture helper, introduced here (first needed by these tests) in `tests/test_pharmacogenomics.py`,
  fixture style per `tests/test_fun_traits.py`: temp SQLite with the real `variants` schema (with and without
  `dp`/`gq`), selected through `GENOME_DB`; `make_genome(rows, wgs=True, track=None, dpgq=True)`; WGS-like
  built by `meta.total_variants >= _WGS_MIN_VARIANTS` (from `tools`) plus one row per autosome. Steps 3-9 and
  the hand-back reuse it unchanged.
- Check (`SiteCall`-level assertions only: `call`, `genotype`, `quality`; nothing about `confidence`,
  phenotype, drugs or whole-gene output, which do not exist yet): tests 7, 7a, 9, the site part of 9a
  (low-confidence row gives `quality = low_confidence`), and the non-WGS / no-`dp`/`gq`-columns / track
  cases of 10 at site level (`not_covered` vs `assumed_reference` vs track-measured), on small test-local
  bundle fixtures. The gene-level halves of 9a and 10 move to step 5.

### 3. Diplotype calling (`pgx.py`)
- `call_diplotypes(gene, calls)` per spec steps 1-8: skip `structural`; enumerate unordered pairs with
  repetition; keep pair iff at each determined site the two defs can be arranged to equal the observed
  unordered genotype (wildcards by set choice); step 2a (no determined site) short-circuit; PharmCAT-style
  score (sum of defs counts, dense reference scores all sites, a wildcard counts one); `conventional_call`
  only for a unique strict top score; natural-sort tiebreak (digit runs numeric); cap listing at 20 with
  true `diplotypes_total`; map to function pair (order-normalised) and phenotype through `phenotypes`;
  activity-score genes sum with `Decimal` and key via `canonical_score`, non-numeric uses CPIC `n/a` key;
  null/absent lookup entry gives candidate `phenotype: null` plus gap reason caveat.
- Phenotype rule (agree and non-null, plus D5 withhold when any site undetermined and agreed phenotype
  equals the derived normal phenotype), `phenotype_candidates`, `phenotype_range` formatting (shared last
  word; unknown names sort last alphabetically), `ambiguity` text templates (names all candidates, the
  same/different-copies sentence, clinical test sentence), the "step 7 no candidate survives" path.
- Drug relevance predicate as one function `relevant_pairs(gene, keys)`; `applies_to_phenotypes` /
  `applies_to_scores` per spec; classification collapsed to string when populations agree; fixed
  `other_genes` caveat; `drugs_note` templates (single place, constants).
- Check: tests 2 (including the `*2` heterozygote candidates and the synthetic-classification
  test-local bundle), 3, 4, 12a, 13, plus phenotype-range formatting and unknown phenotype ordering.

### 4. Gene-specific paths (`pgx.py`)
- DPYD (`dpyd_call`): variant = copy differing from the **reference allele's def** at the site (not
  `ref37`); one copy per site shared by several alleles; HapB3 rules (a)-(e) for rs75017182 /
  rs56038477; `variants_found` (activity below 1.0 or non-numeric) vs `normal_variants_observed`; score =
  two lowest activities with remaining copies at 1.0, Decimal; non-numeric gives `n/a` key without sum;
  phase caveat and `moderate` cap with two or more het decreased variants (`PgxGene.phase_note` is read verbatim
  from the bundle's DPYD `phase_note`, built in step 7, and is null if the bundle has none; no code-side
  template, since the build guarantees DPYD has one; `activity_value_note` likewise passes through; the
  separate fixed-template phase caveat above is unaffected); undetermined defining sites of
  non-normal alleles gives confidence `low`, `activity_label` "at least as low as <s>" or, for an
  all-normal score, withheld (`phenotype` and `activity_score` null, label per spec). `diplotypes` always
  `[]`.
- SLCO1B1 fallback (`slco1b1_fallback`): triggered when no surviving star diplotype or none with a
  phenotype, and rs4149056 determined; function of `T`/`C` derived from the bundle's reference allele and
  the allele defined by `C` alone; fail closed when either allele is not found uniquely; result
  `fallback={site, genotype, function_pair, interpretation}`, top-level `phenotype` null, confidence `low`;
  `rs4149056_genotype` always shown.
- Single-variant genes (`single_variant_call`): `site`, per-copy label, `cpic_wording`, phenotype where
  the lookup has one (ABCG2), `phenotype_note` otherwise; statement that an assumed-reference result rests
  on the absence of a call (D15).
- Check: tests 5, 6, 8 (all sub-bullets).

### 5. Confidence, caveats, `next` (`pgx.py`)
- `confidence_for(...)` per the three ladders (first match wins; contributing-site definition; repeat
  and low-quality demote to `moderate`). Caveat builders from fixed templates; the single
  undetermined-site naming helper (`rsid` else `chrom:pos37`, max 10, "and N more", plain `not_covered` as a
  count only) shared by caveats, DPYD label, `drugs_note` withhold text and `next`; inverted-site note;
  display note on CYP2C19 reference `*38`; skipped-alleles caveat; "newer alleles not covered" caveat from
  provenance `skipped_alleles` (D16); standing assumption caveat. `next` strings:
  `pharmacogenomics(gene="X")`, `query_variant(rsid=...)` / `query_variant(chrom=..., pos=...)`;
  wrapped so a failure never fails the tool.
- Check (gene level only; `PgxOut` and the tool do not exist yet, so everything is asserted on the gene
  result object): test 7b's undetermined-site naming and caveat text (its `next` strings are asserted on the
  `next` builder function directly, the response-level `next` field is checked in step 6), the gene-level
  half of 9a (low-quality call demotes `confidence` to `moderate`, repeat site `low_confidence`), and the
  gene-level half of 10 (non-WGS: nothing assumed, `confidence` `low`/`not_determined`, no normal call).
  Test 14 is not here (step 6).

### 6. Models and the tool (`pgx.py`, `mcp_server/server.py`)
- Pydantic models: `PgxSite`, `PgxDiplotype`, `PgxDrug`, `PgxGene` (common fields; optional gene-specific
  fields per spec), `PgxOut(Capped)` with `LIST_FIELD = "genes"`, `not_callable`, `bundle`, `genome`
  (`looks_like_wgs`, `coverage_track` from `_has_table(conn,"callable_regions")`,
  `reference_assumption`), `disclaimer` (read from the bundle header, once), `notes`, `next`.
- `PgxOut.cap()` override: call `super().cap(budget, offset)`, if it returned `None` and genes were shed
  rewrite `truncation` to name the shed genes and `pharmacogenomics(gene="X")` calls, re-measure
  `len(model_dump_json())`, shed one more trailing gene while over budget and more than one remains
  (rebuild note each time); a single irreducible gene returns the first item as the base does.
- Compact-sites rule when `gene is None` (rows, undetermined other than plain `not_covered`, inverted
  sites); `gene=` lists all sites. `sites_total/measured/assumed/undetermined/not_covered` always full.
- `@mcp.tool() @tool_guard async def pharmacogenomics(gene: str | None = None) -> PgxOut | ErrorOut`. The
  return annotation is mandatory (brief pitfall): without it FastMCP turns every structured error that
  `tool_guard` returns into a `ToolError`. Worker via
  `asyncio.to_thread`, opening `config.connect_ro("genome")` and closing in `finally`. Gene argument:
  case-insensitive; supported gene returns just it with `not_callable=[]`; not-callable gene returns empty
  `genes` and its one entry; anything else `NotFound` listing both sets; gene dropped at load gives
  `PgxBundleUnavailable` with the reason. Bundle failure message exactly per spec ("the pharmacogenomics
  reference bundle is unavailable (<reason>); rebuild with build_pgx_data.py or restore
  mcp_server/pgx_panel.json").
- Docstring: opens "Use when ...", at most 1,500 characters normalised; names scope, says CYP2D6 is not
  callable, carries the research-grade clause; every `name(arg=...)` valid.
- `mcp_server/server.py`: add exactly one line `from . import pgx as _pgx  # noqa: E402,F401`.
- Check: tool appears in `mcp.list_tools()`; `tests/test_steering_text.py` still passes; tests 11, 12, 14
  (top-level disclaimer exactly once with its three clauses, response under `config.max_response_chars()`,
  truncation note naming shed genes) and the response-level `next` field of 7b; the response-size and
  `PgxOut.cap()` truncation tests are written here against test-local bundles (re-pointed at the real bundle
  in step 9). The truncation test asserts, on the final model after `PgxOut.cap()`, that
  `len(out.model_dump_json()) <= budget`, in both the ordinary case and the case where the replacement
  note is longer than the base note, and that the note names the shed genes. Registry error-path tests
  (kept in step 9 against the real bundle): `asyncio.run(mcp.call_tool("pharmacogenomics", {"gene": "NOPE"}))`
  returns a structured `ErrorOut` with `error_type == "not_found"` (no `ToolError` raised), and with
  `PANEL_PATH` pointed at a missing file the same call returns a structured `ErrorOut` with
  `error_type == "not_available"` carrying the spec's bundle-failure message.

### 7. `build_pgx_data.py` (repo root), pure functions first
- Style of `build_pop_freq.py`: stdlib (`urllib.request`, `argparse`, `json`, `decimal`, `gzip`),
  exit codes 0/1/2, idempotent, prints what it did. `pyliftover` for lifting (already in
  `requirements.txt`); do not edit `tools.py`; replicate the 0-based/1-based handling of
  `_lift_to_grch37` (tools.py:342) after reading it.
- **Import hygiene.** `build_pgx_data.py` imports `canonical_score` / `trim_min` from `mcp_server.pgx`, which
  pulls in `mcp_server.tools` and registers every tool as an import side effect. The script therefore does
  no network or filesystem work at import time (all behind `main()`; no module-level downloads, `mkdtemp`
  or file reads), otherwise the hermetic test import breaks.
- Pure, unit-tested functions: IUPAC expansion, `lift_record` parsing (1:1 plus strand else error),
  inversion detection and `alts37 = ({ref38} U alts38) - {ref37}`, indel mapping rules 1-5 (failing on
  zero or several matches, naming site and string), `min` computation via `pgx.trim_min`, single-variant
  reduction (`SINGLE_VARIANT_SITES`), DPYD multi-site-allele check (only HapB3 allowed), drug
  `classification` collapse (multi-gene pair omitted with `other_genes`), numeric keys through
  `canonical_score`, the D2 drug filter, phenotype-gap generation, the header assembly, and the integrity
  checks below (each a function returning a list of failures so it is testable with literal input).
- **Verify (spec build step 4) as code.** `read_fasta_ref(path, chrom, pos, length)` for `--fasta`:
  implemented as a `samtools faidx <fasta> <chrom>:<pos>-<pos+length-1>` subprocess (`subprocess.run`, list
  args, no shell), taking the sequence lines after the header and upper-casing them. `samtools` is already
  required by `prepare_reference.sh` (present at `/usr/bin/samtools`) and handles the bgzip file with its
  `.fai` that `ref/GRCh37_chr.fa.gz` is; stdlib alone cannot do random access into bgzip, and neither pysam
  nor pyfaidx is installed. If `samtools` is not on PATH, or the command exits non-zero (missing `.fai`,
  unknown contig), exit 1 with a message naming the cause. Chrom naming for the lookup: `chr`-prefixed
  (`chr10`, `chrX`, `chrM`-style per the FASTA's own `.fai`) for `--fasta`; bare (`10`, `X`) for the Ensembl
  endpoint. `EnsemblClient` for the public GRCh37 endpoint (`POST .../sequence/region/human`), throttled,
  batched, and cached in the download dir like the CPIC client (the second run is offline). Rules, as pure
  `verify_site(site, seq37)`: indels are compared over the full REF length at the lifted anchor; a mismatch
  is fatal (exit 1, names gene, rsID/position, both bases) unless it is a recognised inversion (GRCh37 base
  equals a base used by some definition at that site: `inverted: true`, verified by `ref37 == source`, counted
  in `ref_verified`); a GRCh37 base that differs from the GRCh38 base but is used by no definition is exit 1.
  Unit tests with literal sequences for match, SNV mismatch, indel mismatch past the first base, inversion,
  and differs-but-unused. Hermetic `read_fasta_ref` test (needs `samtools`, which is present; if absent
  the test fails loudly, no skip): write a tiny uncompressed FASTA with a `chr`-named contig to a temp dir,
  run `samtools faidx` once in the test to create the `.fai`, then assert known single bases and a
  multi-base indel-length REF (for example 7 bases) come back at the right 1-based positions, plus the
  clear exit-1 error for an unknown contig.
- **Integrity checks (spec build step 8), all exit 1:** every site has `chrom`/`pos37`/`ref37`/`alts37`;
  every non-structural allele of every v1 gene has a function; every activity-score allele has an
  `activity` key present (non-numeric kept verbatim and counted per gene, never a failure); single-variant
  genes (VKORC1, ABCG2, CYP4F2) each reduce to exactly one site (`site_rsid`) and exactly two alleles, with
  the dropped site and allele counts equal to the header `counts`; every `min` pair is distinct per alt for
  every site (separate check); and the spec's "Minimal forms" rule implemented literally: after suffix
  trimming, if the trimmed ref and alt both have length of at least 2 and share their second base (the input
  was not left-aligned), the build fails naming the site. Each gets a failing and a passing literal-input
  unit test (the two minimal-form checks are tested independently of each other).
- **Phenotype gaps.** For every function pair (or numeric / `n/a` score key) that can occur from the gene's
  alleles and is absent from CPIC's `gene_result_lookup`, the build writes an explicit `null` entry in the
  gene's `phenotypes` and a reason in `phenotype_gaps` (never invents a phenotype); step 1's loader accepts
  this shape and test 12a depends on it. Unit test: lookup missing one pair gives `null` plus reason; a
  present pair is untouched.
- **D2 drug filter.** Only pairs at CPIC level A, A/B or B are bundled; pairs with `guideline_url` null are
  kept and counted in `counts.pairs_without_guideline_url`; prose is discarded. Unit tests with literal
  `pair_view` rows (level C/D dropped, null URL kept and counted).
- **Pinned versions.** Constant `PHARMCAT_VERSION = "3.4.0"` (research verified release v3.4.0, asset
  `pharmcat_positions_3.4.0.vcf`, 64,934 bytes). When `--pharmcat-positions` is absent the script downloads
  `https://github.com/PharmGKB/PharmCAT/releases/download/v{PHARMCAT_VERSION}/pharmcat_positions_{PHARMCAT_VERSION}.vcf`
  into the download dir (cached; size compared with 64,934 and reported, a different size is printed, not
  fatal). When `--pharmcat-positions PATH` is given, the version is parsed from the filename
  (`pharmcat_positions_<ver>.vcf`, optional `.bgz`/`.gz`) else from a `##PharmCAT...version` style VCF header
  line; if neither yields one, exit 1 naming the file. `pharmcat_version` and `pharmcat_positions_file` in
  the header come from that value. `cpic_version` and `cpic_data_release_date` come from the GitHub API
  response for `CPIC/cpic-data` latest release (`tag_name`, `published_at` date) fetched through the same
  caching client, so a cached second run reads them from cache and yields identical bytes; they are never
  `now()`-derived. Unit tests: version parsed from filename, header fallback, undeterminable gives exit 1.
- **Header** assembled by one function: `schema_version` (1), `panel_version`
  (`cpic-<ver>+pharmcat-<ver>`), `provenance` (`cpic_version`,
  `cpic_data_release_date`, `date_accessed`, `pharmcat_version`, `pharmcat_positions_file`, `source_urls`,
  `genome_build` `GRCh37`, `licence_note`, plus `skipped_alleles`, see D16 below), every `counts` key of the
  spec table (`genes`, `sites`, `snv_sites`, `non_snv_sites`, `lifted`, `ref_verified`, `inverted_sites`,
  `skipped_alleles`, `skipped_structural`, `single_variant_dropped_sites`, `single_variant_dropped_alleles`,
  `drug_pairs`, `pairs_without_guideline_url`, `non_numeric_activity_alleles` as gene-to-count object) and
  `disclaimer` (the D10 text, held once as a constant in the build, read by the tool from the header in
  step 6). Per gene: `kind`, `site_rsid` (single-variant only), `reference_allele`, `lookup`
  (`function_pair` / `activity_score`), `display_notes`, `skipped_alleles`, and, where CPIC gives one,
  `activity_value_note` and `phase_note`. `phase_note` is copied verbatim from the CPIC diplotype notes
  (`notesondiplotype`, the source the spec cites for the different-copies assumption); `activity_value_note`
  from CPIC's activity-value note for the gene. Both are read by one pure function `gene_notes(cpic_gene)`
  with the exact CPIC field names confirmed against the API response in step 8 (a mismatch fails the
  integrity check below, never a silent omission); a key is written only when CPIC gives non-empty text.
  Integrity check: DPYD must carry `phase_note` (exit 1 otherwise). Tests: counts recomputed from a
  literal mini-bundle equal the header; `gene_notes` on literal CPIC input yields both keys when present,
  omits them when empty, and the DPYD-without-`phase_note` integrity check fails.
- CLI flags per spec: `--fasta`, `--pharmcat-positions`, `--chain`, `--download-dir`, `--date-accessed`,
  `--output`. `--download-dir` defaults to `tempfile.mkdtemp(prefix="pgx-build-")` created inside `main()`
  and printed at start; exit 2 when the resolved path is inside the repo. `--chain` defaults to
  `config.liftover_chain_path()`; when that file is absent the chain is downloaded from UCSC
  (`hg38ToHg19.over.chain.gz`) into the download dir and used. CPIC client throttled to 2 req/s with
  on-disk cache in the download dir. Join CPIC sites to positions VCF on GRCh38 `(chrom,pos)`.
- **D16 behaviour (skip whole allele).** A CPIC allele with any defining site absent from the positions VCF
  is skipped whole, never kept on its remaining sites. A site used only by skipped alleles is not written
  to the bundle's sites; the reference allele stays dense over the remaining (kept) sites. **Core guard is a
  presence check, not a skip check:** `CORE_ALLELES` is a constant of `(gene, allele)` pairs listing exactly
  D16's list; after scope filtering, every pair must exist as a non-structural allele in the output bundle,
  else exit 1 naming the missing pair (this fires whether the allele was skipped for skew, is absent from
  CPIC, or the constant's spelling does not match). The constant's allele names (for DPYD e.g.
  `c.1905+1G>A (*2A)`, `c.1129-5923C>G, c.1236G>A (HapB3)`) are copied from the CPIC API response during the
  step 8 real run, not typed from memory; the first real run fails loudly on any spelling mismatch and the
  constant is corrected from the response. **Where it is recorded:**
  each skipped-by-skew allele is one entry `{gene, allele, reason}` with reason
  `"defining site absent from PharmCAT positions <ver>"` (distinct from `"structural"` and
  `"no defining variants"`), written in all three places so they agree: `provenance.skipped_alleles`
  (D16; whole-panel list), the gene's own `skipped_alleles` (feeds the runtime caveat "alleles CPIC defines
  but this panel skips: N" and the D16 "newer alleles are not covered" caveat per gene), and counted in
  `counts.skipped_alleles` (the header-counts integrity test in step 9 checks counts against the bodies).
  Unit tests with literal inputs (class `BuildScriptTests` in `tests/test_pharmacogenomics.py`): (1) an allele
  with one of its sites missing from the VCF is skipped whole and not present in the output even though
  its other sites exist; (2) a site used only by skipped alleles is not written; (3) the reference allele
  has defs at exactly the remaining sites; (4) a skipped core-list allele (e.g. CYP2C19 `*17`) gives exit 1
  naming it, a skipped non-core allele does not; (4b) a core pair absent from the output for any other
  reason (misspelled name, not in the CPIC input) also gives exit 1 naming it; (5) the three recording
  places agree.
- **CLI usage contract tests** (`BuildScriptTests`, calling `build_pgx_data.main([...])`, no network):
  `--download-dir` resolving inside the repository returns exit 2 before any download is attempted (a
  patched opener that fails the test if called); a malformed `--date-accessed` (e.g. `2026-13-45`, `today`)
  returns exit 2; and header assembly with `--date-accessed 2026-01-02` yields
  `provenance.date_accessed == "2026-01-02"` (the spec's determinism guarantee).
- Deterministic output: `sort_keys=True`, newline-terminated, atomic temp-file rename.
- Test import: plain `import build_pgx_data` at the top of `tests/test_pharmacogenomics.py`, the repo
  precedent for root scripts (`import build_pop_freq` in tests/test_tools.py:1223,
  `build_genome_summary` in tests/test_summary_hooks.py:31, tests/test_discover.py:24). No `importlib`.
- Check: `BuildScriptTests` green; network paths are exercised only by step 8 (the `read_fasta_ref`
  function itself is covered hermetically above; its use as the verification source in a full build is not,
  because step 8 uses Ensembl, which is stated in the hand-back).

### 8. Real run of the build, producing `mcp_server/pgx_panel.json`
- Command (downloads under the scratchpad, never the repo):
  `$PY build_pgx_data.py --download-dir /tmp/claude-1000/s/470482332199/scratchpad/dl/pharmacogenomics --date-accessed $(date +%F)`
  No `ref/` here, so the chain is downloaded and verification goes through the Ensembl GRCh37 endpoint
  (stated in the hand-back).
- The `CORE_ALLELES` names are verified against the CPIC responses on this run (see step 7); the presence
  check must pass before the output is accepted.
- Record and report: gene count, SNV / non-SNV site counts, lifted and REF-verified counts (expect equal
  to `sites`; compare with 595 + 13 across the researched larger gene set), inverted sites (expect exactly
  CYP3A5 rs776746, CYP2C19 rs3758581, DPYD rs1801265), skipped alleles, per-gene non-numeric-activity
  counts, the full indel string-to-allele mapping table, drug pairs per gene, file size (within a factor
  of 1.5 of 90 KB or reported), CPIC and PharmCAT versions. Re-run once with the same `--date-accessed`
  and `diff`/`cmp` the output to prove byte-identical (offline from cache).
- Delete downloaded files over 5 MB afterwards. If the network is unavailable, stop and report; do not
  hand-write the bundle.
- If the build surfaces a phenotype name outside `PHENOTYPE_ORDER`, extend the constant at the position its
  severity implies and say so in the hand-back.
- The hand-back tables are generated in step 13, after the real-bundle tests exist.

### 9. Real-bundle tests, `tests/test_pharmacogenomics.py`
- Uses `make_genome` from step 2. Rows for named sites read `chrom/pos/ref/alt` from the bundle by rsID (not
  hard-coded) apart from the pinned checks of rs4244285 `G>A` at 10:96541616 and rs12248560 `C>T` at
  10:96521657.
- **Migration from the toy bundle.** After this step every behaviour test of spec Tests 1-14 (including 7a,
  7b, 12a) runs against the real `mcp_server/pgx_panel.json` (the default `PANEL_PATH`). Scaffolding written
  in steps 1-6 against the toy bundle is migrated (re-pointed at real genes and rsIDs read by rsID from the
  bundle) or deleted if duplicated; the toy bundle dict and any test that only asserts toy-specific values are
  deleted. Test-local bundle copies (a real-bundle dict edited in memory, written to a temp file via
  `PANEL_PATH`, loader-fed) survive only where the spec allows: synthetic classification Strong /
  No Recommendation, `null` lookup gap (test 12a, only if the real bundle has no gap), three-phenotype range,
  unknown phenotype string, CYP2C9 `applies_to_scores` if the real bundle lacks a score-differing
  classification, loader failure cases (test 12), and the D16 caveat test below. Before finishing the step,
  list each former toy test with its disposition (migrated / deleted / kept-local with the spec reason) in
  the checkpoint note; no required behaviour may be covered only by a toy bundle.
- **D16 runtime caveat test.** Use a test-local copy of the real bundle with one allele added to
  `provenance.skipped_alleles` and the gene's `skipped_alleles` (and `counts.skipped_alleles` incremented),
  unless the real bundle already has a skew-skipped allele (then use it). Assert the gene result carries the
  "newer alleles are not covered" caveat, naming the gene's count, and that a gene with none carries no such
  caveat.
- **Bundle-integrity list** (spec "Bundle integrity tests"): every item in that list, plus the two
  integrity tests the list does not cover, named explicitly here:
  1. `PHENOTYPE_ORDER` coverage (spec "Phenotype range"): fails if any non-null value of any diplotype
     gene's `phenotypes` lookup, or the SLCO1B1 fallback result strings, is neither in `PHENOTYPE_ORDER` nor
     `Indeterminate`. (A failure means extending the constant, see step 8.)
  2. Canonical key test (spec "Genes > drugs"): every numeric `classification` key of CYP2C9 and DPYD drug
     entries is in `canonical_score` form and is a key of that gene's `phenotypes` lookup.
  Also the header-counts test: every `counts` key recomputed from the body (including
  `skipped_alleles` against `provenance.skipped_alleles` and the per-gene lists, `non_numeric_activity_alleles`
  per gene), plus `ref_verified == sites == lifted`, the inverted set equal to exactly the three known
  sites, and `disclaimer` present in the header.
- Also: build-script pure-function tests (step 7), response-size tests (four all-gene fixtures and
  single-gene CYP2C9 / DPYD under `config.max_response_chars()`; lowered `GENOSCOPE_MAX_RESPONSE_CHARS`
  truncation test where the replacement note is longer than the base note; both assert
  `len(out.model_dump_json()) <= budget` on the final model after `PgxOut.cap()`, and that the note names the
  shed genes), the two registry error-path tests from step 6 (`NOPE` gives `not_found`, missing bundle
  gives `not_available`, both via `mcp.call_tool`), the not-callable set
  disjointness with CYP2D6 present.
- **Core-allele presence test on the real bundle:** every `(gene, allele)` in `build_pgx_data.CORE_ALLELES`
  exists as a non-structural allele in `mcp_server/pgx_panel.json` (same rule as the build guard).
- **Decision point before pinning (`conventional_call`).** First run the real-bundle fixtures for CYP2C19 `*2`
  heterozygote (rs4244285 + rs12769205 het), TPMT `*1/*3A` vs `*3B/*3C`, and the SLCO1B1 classics (CYP4F2
  exempt) and compare the `conventional_call` candidates with research's PharmCAT Table 1 expectations. If
  they match, pin them. If any does not, remove the `conventional_call` field, its ambiguity wording and its tests from
  `pgx.py` and `tests/test_pharmacogenomics.py` in this step, and record the outcome (kept or removed)
  in the checkpoint note; then re-run the focused and full suites before continuing. Step 11 writes the
  `specs/mcp.spec.md` block with or without `conventional_call` according to that outcome. Step 13 only
  reports the outcome.
- Pin the all-reference diplotypes and `conventional_call` candidates only from what the real bundle yields
  (D13); each test docstring says why (e.g. missed inversion flips CYP3A5 for 86 percent of Europeans).
- Every test hermetic: no network, no skips; each test that sets env vars or module caches restores them
  (reset bundle cache in `setUp`/`tearDown`).

### 10. `mcp_server/PGX_DATA.md`
Bundle description, CPIC and PharmCAT versions and dates, rebuild command, attribution (CPIC, ClinPGx; no
logo), licence position exactly as research found it (D1: `cpic-data/LICENSE.md` CC0 1.0, clause 6 pointing
to ClinPGx's CC BY-SA 4.0 terms; owner decides), PharmVar not used, PharmCAT used only for positions
(MPL-2.0), single-variant reduction accounting, skipped alleles (D16), any extra inverted sites.

### 11. Specs and backlog move
- `specs/mcp.spec.md` section 8 (line 314) is a numbered tool table (rows 1 to 6, `query_variant` to
  `genome_summary`) followed by "Implementation notes" bullets; it has no per-tool subsections. Add row 7
  `pharmacogenomics` to the table (source `result.sqlite` x `mcp_server/pgx_panel.json`, cache none, status
  per neighbours' style), then add this stream's own block in the implementation-notes style (a bullet
  headed **pharmacogenomics**) covering arguments, result, bundle, D10 wording and the cross-reference to
  17.A (guideline prose deferral unchanged). Touch no other row or section.
- `git mv specs/backlog/pgx-star-alleles.spec.md specs/implemented/` and add the line
  "Superseded by specs/pharmacogenomics/spec.md".

### 12. Full verification
Run both required suites (below), confirm zero skips and counts (baseline 425 plus new, upload 6/6).
`git status` shows only the files this stream may edit (`build_pgx_data.py`, `mcp_server/pgx.py`,
`pgx_panel.json`, `PGX_DATA.md`, `tests/test_pharmacogenomics.py`, one line in `server.py`, the spec edits,
the backlog move, and this stream's `specs/pharmacogenomics/` files).

### 13. Hand-back document (final step, report only, no shipped-code changes)
Run after step 12, using `make_genome` and the real bundle through the tool functions (an all-reference
WGS-like fixture, then the classic-ambiguity fixtures). Assemble the hand-back as the stream's final report
with every item the brief and spec "Real run" require:
- counts versus research's 595 SNV + 13 indel/repeat sites (bundle gene set is 11 genes, so differences are
  explained, not forced), bundle size in bytes versus about 90 KB (factor 1.5), CPIC and PharmCAT versions;
- sequence source used for verification (Ensembl GRCh37 endpoint, no `ref/` here);
- inverted sites found (expect the three known), skipped alleles (D16 list with reasons, structural and
  definition-less separately);
- per-gene count of non-numeric-activity alleles; the indel string-to-allele mapping table;
- per-gene all-reference result (diplotype; DPYD score and phenotype; single-variant genotype);
- the `conventional_call` candidate for CYP2C19 `*2` heterozygote (rs4244285 + rs12769205 het), TPMT
  `*1/*3A` vs `*3B/*3C`, SLCO1B1 classics (CYP4F2 exempt), as pinned in step 9; report whether the step 9
  decision point kept or removed the `conventional_call` flag (no code change happens in this step);
- any `PHENOTYPE_ORDER` extension; whether any `tools.py` / `schemas.py` edit was needed (expected none);
- the step 9 toy-test disposition list and the final test counts (baseline 425 plus new, upload 6/6).

## Testing

- Existing coverage to keep green: `tests/test_steering_text.py` (docstring length, tool/param names),
  `tests/test_tools.py`, `tests/test_fun_traits.py`, `tests/test_discover.py`, `tests/test_summary_hooks.py`,
  `tests/test_upload.py`.
- New: `tests/test_pharmacogenomics.py` (steps 1-9 and 13 above).
- Commands (CLAUDE.md-independent, from the brief; both must pass with zero skips):
  - `GENOSCOPE_USAGE_LOG=off /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python -m unittest discover -s tests`
  - `GENOSCOPE_REQUIRE_AUTH=0 /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python tests/test_upload.py`
  - Focused: `GENOSCOPE_USAGE_LOG=off $PY -m unittest tests.test_pharmacogenomics -v`

## Verification (end to end)

1. After step 8: open `mcp_server/pgx_panel.json`, confirm header (versions, date, counts equal body),
   size, and that the inverted list is exactly the three known sites.
2. Through the real MCP registry (`asyncio.run(mcp.call_tool("pharmacogenomics", {}))` against a WGS-like
   fixture genome via `GENOME_DB`): all-reference genome returns the pinned per-gene diplotypes,
   `genome.reference_assumption == "assumed_on_wgs_like_genome"`, disclaimer once, CYP2D6 under
   `not_callable`.
3. Add `rs4244285` het and `rs12769205` het: `phenotype null`, `phenotype_range` "Intermediate or Poor
   Metabolizer", drugs non-empty with `applies_to_phenotypes`.
4. Same genome on a non-WGS fixture: nothing assumed, confidence `low`/`not_determined`, no normal call.
5. Corrupt or remove the bundle (temp `PANEL_PATH`): `not_available` message, no crash.
6. Hand-back lists the per-gene all-reference diplotypes and `conventional_call` candidates for the
   orchestrator's CPIC / PharmCAT check.

## Risks

- **Network dependence of the build** (CPIC API, GitHub release assets, UCSC chain, Ensembl): cache all
  responses in the download dir, throttle, retry with backoff on 429/5xx; if unavailable the stream
  stops and reports rather than hand-authoring data.
- **CPIC live vs PharmCAT pinned version skew**: handled by D16 (skip whole allele, count, name,
  core-list failure); core list is a constant in the build script with a unit test (step 7 `BuildScriptTests`, D16 cases 1-5).
- **Coordinate inversion / strand errors** (highest risk, CYP3A5 flips 86 percent of Europeans): sites
  store `ref37` verified against GRCh37 sequence; inversion flagged by the build from data; independent
  test pins the three known sites and fails on any addition.
- **Indel / repeat matching** (UGT1A1, NUDT15, CYP2C9 and TPMT indels): normalisation by `min` forms,
  tests with both row spellings and mixed-form combination; repeat sites always `low_confidence`.
- **Assumed-reference on WGS** may hide missing calls: labelled and counted always; no frequency guard
  (D15); follow-up named.
- **Response size** (CYP2C9 88 sites, DPYD 83): compact-sites rule and the `PgxOut.cap()` override,
  tested at the budget edge.
- **Importing private helpers from `tools.py`**: if a signature differs from this plan's reading at coding
  time, adapt `pgx.py`, not `tools.py`.
- **Licence ambiguity** of CPIC data (CC0 vs CC BY-SA): recorded verbatim in `PGX_DATA.md` for the owner.
- **Docstring limit**: 1,500 characters is tight with the warning clause; measured by the existing test.
- **pytest-less runner**: tests use `unittest` and must not depend on test order (reset module caches).

## Open questions

None. (Judgement calls were settled by D1-D16. Implementation-level choices made here: the build imports
`canonical_score` and `trim_min` from `mcp_server.pgx` so both sides share one definition; the build uses
stdlib `urllib` rather than adding a dependency.)

## Deviations

Recorded by the implementer. Each keeps the spec's honesty rules; the real CPIC v1.61.0 data drove
most of them.

1. **Order of work**: the toy test bundle was skipped; the real bundle was built first (step 3 before
   steps 4-7) and every behaviour test runs against it, with test-local copies only for the synthetic
   classification, the lookup gap, the CYP2C9 score-union case and loader failures.
2. **Indel site join**: CPIC gives indels/repeats at the 3'-shifted HGVS position, PharmCAT at the
   left-aligned anchor, so the exact `(chrom,pos)` join failed for all 13 indel sites. Non-SNV sites join
   to the unique same-gene indel row whose anchor is 0-20 bp upstream; SNVs still join exactly.
3. **Indel wording**: added rotation-equivalent block comparison (`insCGGG` = VCF `C>CGCGG`), a literal
   insertion/deletion rule relative to the reference value (`GG` vs `G`), and the `X or Y` repeat form
   (NUDT15 `GAGTCG(3) or GAGTCG(4)`, stored as a wildcard). The mapping table is printed by the build.
4. **Alleles without a CPIC function** (CYP2C19 *40 *41, CYP3A5 *10 *11, SLCO1B1 *50-*58, CYP2C9
   *76-*94, VKORC1/CYP4F2 by design): kept for matching with `function: null` rather than failing the
   build; any diplotype containing one has `phenotype: null` with the reason "CPIC has not assigned a
   function to X". The integrity rule became "every allele has a `function` key"; a new count
   `counts.alleles_without_function` records them. CYP2C9 activity `null` (19 alleles) is treated as
   non-numeric like `n/a`.
5. **No CPIC activity-value note field exists**, so `activity_value_note` is not written; CPIC's
   `gene.notesondiplotype` supplies DPYD `phase_note` and a `diplotype_note` for CYP2C9, VKORC1, CYP4F2.
6. **Multi-gene drug pairs** (thiopurines TPMT+NUDT15, rosuvastatin ABCG2+SLCO1B1, fluvastatin
   CYP2C9+SLCO1B1, etc.): classification is omitted (null) and `other_genes` set; the caveat says "see
   the X result in this response" when X is a supported gene and "not called by this tool" otherwise.
7. **`conventional_call` not shipped** (spec gate, step 9): on CPIC's data the realistic CYP2C19 *2
   carrier (rs4244285 + rs12769205 het) scores *2/*35 (7) above *1/*2 (5), unlike PharmCAT's Table 2.
   TPMT and SLCO1B1 cases agree with PharmCAT, but one disagreement is enough to withhold the field.
   The score counts own-definition sites among determined sites only.
8. **Spec test 10 fixture**: losing rs1142345 opens *3C, so candidates disagree instead of being
   withheld; the test uses TPMT rs753545734 (no-call leaves only *1/*1). Spec test 5 fallback uses
   rs4149056 + rs185905373 + rs556524705 het (no star pair fits); the three suggested hets fit *4/*40.
9. **Bundle size** 144,103 bytes, above 1.5 x the 90 KB prototype, because of per-site `grch38`,
   `min` and flag fields and two more genes. Not trimmed; reported.
10. **Skipped/structural alleles are absent from `alleles`** (no `structural` field); they are named in
    the gene's `skipped_alleles` and in provenance.
11. **GRCh37 verification** used the public Ensembl GRCh37 REST endpoint (no local FASTA); 320/320
    sites verified, 3 inverted (CYP2C19 rs3758581, CYP3A5 rs776746, DPYD rs1801265).
12. **Top-level `next`** names drill-downs only for diplotype genes with no phenotype or genes with
    low/not-determined confidence (single-variant genes with no CPIC phenotype are not "unresolved").

## Deviations, round 2 (review fixes D17-D24)

Eleven defects from the independent review. What changed, beyond the decisions themselves:

13. **Scoring is now PharmCAT's rule** (D17), read from `NamedAllele.initialize` /
    `scoreForSample`, `DiplotypeMatcher.scoreForSequencePair` and `DataManager.fixCyp2c19`: the
    build marks CYP2C19 `*1` `score_dense: true`; a wobble cell scores 0 when the base assigned to
    that copy is the GRCh38 reference; the score is maximised over each site's two arrangements.
    `*1/*2` now scores 38 against `*2/*35`'s 4, matching Disclaimers Table 2. Every Table 1 and
    Table 2 row covering a v1 gene is pinned (21 rows), with three documented exceptions:
    NUDT15 `*2` and CYP2C19 `*43`-`*52` are not in the bundle (asserted as skipped), and CPIC now
    defines `*22` at rs2031308986, so the `*1/*71` row's lower-score partner is `*10/*12`.
14. **`conventional_call` ships and decides the phenotype** (D18) with CPIC frequencies on the
    alternatives (D19). Deliberate interactions: D5 still wins (a top-scoring candidate whose
    phenotype is the gene's normal one is withheld when any defining site is unread), and a top
    candidate CPIC gives no phenotype cannot report one, so those cases fall back to the
    tied/disagreeing path. Frequency notes are capped at the first 8 listed alternatives
    (`MAX_FREQ_NOTES`) to keep the all-genes response inside the cap.
15. **Duplicate evidence** (D21) is detected per site allele: copies for one allele must come from
    one row. Two rows naming different alleles, and a reference row beside a variant row, still
    combine as before.
16. **D22's explanation** is emitted once per response as a top-level note (not per gene) so that
    11 genes do not repeat 200 characters; it appears in `gene=` responses too.
17. **D20** is applied in all three calling paths (diplotype, DPYD, single-variant) via
    `_no_measured_row`, which asks whether any determined site has a genome row - so a
    coverage-track-only result is also capped at moderate.
18. **D23**: `DISCLAIMER` and `NEVER_ADVISE` are constants in `pgx.py`; `build_pgx_data.py` imports
    `DISCLAIMER` so the bundle's copy cannot drift, and the loader rejects a non-string one.
19. **Point 9** is fixed twice over: `_validate_gene` now type-checks `skipped_alleles`,
    `display_notes`, `site_rsid`, allele `activity`/`label`/`frequency`/`score_dense` and each
    drug's `guideline_url`/`other_genes`/`classification`, and the worker converts any unexpected
    exception into the structured `not_available` after logging it.
20. **Site validation now requires `grch38.ref`** on every site, because the wobble rule needs the
    GRCh38 base at call time.
21. **Wording**: the inverted-site caveat names only the allele whose sole defining variant is that
    site and counts the rest; the skew caveat says "a different allele"; the SLCO1B1 fallback
    credits PharmCAT only for the no-call case; the DPYD phase sentence says "at most one
    decreased/no-function variant is heterozygous"; the docstring gives G6PD's real reason and no
    longer says "affected drugs".
22. Each of the 26 behaviours added or fixed in this round was mutation-tested: the code was broken
    once per behaviour and the suite confirmed red.
