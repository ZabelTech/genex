# Plan: `clinical_variants` tool, ClinVar catalog and ACMG SF list

Implements `spec.md` exactly, with `decisions.md` (D1-D16) binding. Where D14 changes the
spec it is applied as below (Step 6). Repo rules from `CLAUDE.md` apply: surgical edits,
read before write, tests state WHY in their docstrings (rule 8), no skipped tests, fail
loud. No git push, no PR, no deploy; never touch `/home/robert/genex`.

Python: `/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python` (called `$PY` below).

## Approach

Build bottom-up so each step leaves the suite green:

1. Config path function (tiny, unlocks both builder and tool).
2. Bundled `acmg_sf.json` (data only) with its own test.
3. `build_clinvar.py` as importable functions (`build_catalog(...)`, `main(argv)`), so tests
   build a synthetic catalog by calling the builder's own code on a small VCF/GenCC text.
4. `clinical.py` in two layers: first the **pure, table-driven logic** (constants, ACMG
   loader and rules, genotype parsing, interpretation table, caveats, ordering key, call
   string construction), unit-tested with no database; then the **pipeline** (join,
   enrichment, gates, paging, models, tool registration).
5. Docs, then the one real-data builder run, then the full suites.

Decisions on non-obvious choices:

- **Join:** `ATTACH` the catalog read-only onto the genome connection and run one SQL join
  driven from the catalog side (`FROM c.variants cv CROSS JOIN main.variants gv ON gv.chrom=cv.chrom
  AND gv.pos=cv.pos AND upper(gv.ref)=cv.ref AND upper(gv.alt)=cv.alt WHERE cv.stars>=1`).
  `CROSS JOIN` is the query as written, not a fallback: SQLite treats it as a fixed join order.
  A plain `JOIN` was reproduced on a read-only ATTACH (5,000-row genome, 100-row catalog) and
  the planner chose `SCAN gv` + `SEARCH cv`, i.e. it scanned the genome table; with `CROSS JOIN`
  it gave `SCAN cv` + `SEARCH gv USING INDEX idx_variants_pos`. The planner's choice depends on
  table sizes and statistics, so only the forced order makes a tiny-fixture plan test meaningful.
  With the forced order the planner scans the 369k catalog rows and probes the genome's `(chrom,pos)` index
  (`idx_variants_pos`), so the 4.87M-row table is never scanned. Rejected: per-chromosome
  Python probing (more code, same cost). The catalog is first opened with
  `config.connect_ro("clinvar")` to get the spec's `NotFound` and to validate tables/meta, and
  its resolved path (`config.clinvar_db_path()`) is then attached via
  `ATTACH 'file:<path>?mode=ro' AS c` (the connections are created with `uri=True`, which
  also enables URI filenames in `ATTACH`). Verified in Step 5 by an `EXPLAIN QUERY PLAN`
  assertion that the genome side uses `idx_variants_pos`.
- **Everything the match needs is selected once** (genome row + catalog row), then
  deduplicated in Python (`rowid` order for the "first row carrying the ALT" rule; location
  key merge for duplicate-location records). Matches are at most a few thousand.
- **Interpretation is a pure function** `interpret(chrom_class, zygosity, M, G, partner,
  low_penetrance)` returning `(token, text)`, so the totality test (spec test 21) enumerates
  the cross product without a database.
- **0-star rows are stored, never queried** (`cv.stars>=1` in the join; D15: never counted).
- **Stdlib only** in the builder, as specified.

## Steps

### Step 1. `mcp_server/config.py`: path function

- Add after `prs_db_path`:
  `def clinvar_db_path() -> str: return os.environ.get("CLINVAR_DB") or str(SCRIPT_DIR / "data" / "clinvar.db")`
  with a one-line docstring.
- Extend `_RESOLVE` with `"clinvar": clinvar_db_path` and `_ENV` with `"clinvar": "CLINVAR_DB"`.
  Nothing else in the file changes (the `connect_ro` docstring label list is left alone).
- Check: `$PY -c "from mcp_server import config; print(config.clinvar_db_path())"`; the full
  suite still passes (`connect_ro` message for a missing catalog reads "clinvar data is not
  available on this server", suggestion "set $CLINVAR_DB to a valid path").

### Step 2. `mcp_server/acmg_sf.json`

- Transcribe the 84 genes of `research.md` §4 table (one object per gene:
  `gene, phenotype, inheritance, rule, added`), top-level `version "3.3"` and the `citation`
  object from spec Part 2. Facts only, no prose.
- Rule assignment: all AD genes and LDLR (`SD`) `any_plp`; LMNA
  `any_plp_missense_needs_evidence`; TTN `truncating_only`; MUTYH, CASQ2, TRDN, BTD, CYP27A1,
  GAA, RPE65, ATP7B `two_plp_variants` (`AR`); GLA, OTC `xl_any_plp` (`XL`); ABCD1
  `xl_not_single_het` (`XL`); HFE `specific_variant_homozygous` (`AR`) with `variant`
  `{rsid rs1800562, chrom chr6, pos 26093141, ref G, alt A, hgvs NM_000410.3:c.845G>A}`;
  APOB, PCSK9 `AD`. `added` per the table's Since column (multi-gene rows expand to one
  entry per gene: SDHD/SDHAF2/SDHC/SDHB 1.0 and MAX/TMEM127 3.0; DCM row: TNNT2 1.0, LMNA 1.0,
  FLNC 3.0, TTN 3.0, BAG3/DES/RBM20/TNNC1 3.1, PLN 3.3; CALM1-3 3.2; BRCA1/BRCA2 1.0, PALB2
  3.0; others as listed).
- Check: a quick script counts 84 distinct symbols (the unit test in Step 4 enforces it).

### Step 3. `build_clinvar.py` (repo root, executable, style of `build_pop_freq.py`)

Structure (all stdlib; every function importable by tests):

- `class BuildError(Exception)` (runtime failure, exit 1) and `class UsageError` (exit 2).
- Constants: `_STARS` (the 9-row map from spec, keyed on the underscore form),
  `_KEEP_TERMS` (the four kept terms), `_NONSOM_BITS = 1|4|8|16|32|64|128`,
  `_REQUIRED_INFO` (the 12 ids), `_CONTIGS` (`1..22,X,Y` -> `chrN`, `MT` -> `chrM`),
  `_MOI_MAP` (GenCC title -> `AD/AR/SD/XL/MT/YL/DG`), kept strengths `Moderate/Strong/Definitive`
  with rank for "strongest seen".
- `read_header(lines)` -> release date; fails (BuildError) on missing/ill-formed `##fileDate`,
  `##reference` not containing `GRCh37`, or any missing required INFO id (names it).
- `parse_info(field)` -> dict (split on `;`, `k=v`).
- `classify(info)` -> `(sig_class, low_penetrance, other_terms)` or `None` (rule 3);
  `stars_for(revstat)` raises BuildError naming an unknown string (rule 5);
  `origin_is_somatic_only(origin)` (rule 4).
- `parse_conditions(clndn, clndisdb)` (aligned only when `|` counts are equal; MONDO
  `MONDO:MONDO:n` -> `MONDO:n`; `MedGen:Cn`), `parse_genes(geneinfo)` (symbol, gene_id, file
  order, `|`-separated, `sym:id`), `consequence_names(mc)` (unique SO names in order),
  `parse_af(v)`.
- `iter_vcf(path)` opens `.gz` with `gzip.open(..., "rt")` else plain text; streams lines.
- `build_catalog(vcf_path, gencc_path, out_path, source_name=None, log=print, built_at=None)` -> counts dict
  (`built_at`: optional ISO-8601 UTC string; when None the wall clock is used, so production behaviour is unchanged; tests pin it for determinism, see Step 6 D14):
  writes `<out>.tmp` (removed first and on any failure), creates the schema of the spec
  (tables, the three indexes + gencc indexes), applies rules 1-5 in order counting
  `dropped_contig / dropped_ref_is_variant / dropped_significance / dropped_somatic`, with the
  rule-2 side counter `ref_is_variant_records` (rules 3-5 evaluated on ALT `.` rows for the
  count only; an unknown review status on such a row is not an error, since the row is not
  stored — use a non-raising variant of the star lookup). Batches inserts with `executemany`
  every ~50k rows. Then loads GenCC (`load_gencc`), writes `meta`, `os.replace` on success.
  Zero kept rows -> BuildError.
- `load_gencc(path, gene_symbols)`: `csv.DictReader(delimiter="\t")`; required columns check
  (`gene_symbol, disease_curie, moi_title, classification_title, submitted_run_date`);
  keep Moderate/Strong/Definitive only, drop MOI `Unknown`, unknown MOI title on a kept
  strength row -> BuildError naming it (ignored on other rows), `mondo` only for `MONDO:`
  curies, one row per `(gene, mondo, moi)` with strongest strength, only genes present in
  `variant_genes`; returns rows kept, `run_date` (max `submitted_run_date`), and how many
  catalog genes have any GenCC row.
- Downloads: `download(url, dest)` via `urllib.request`; `--download` also fetches `.md5`
  and compares (`hashlib.md5`, chunked); mismatch -> BuildError. A local `--vcf` is md5-checked
  only when a sibling `<vcf>.md5` exists. `--workdir` default `tempfile.mkdtemp`, removed on
  exit unless given.
- `main(argv=None) -> int`: argparse as in the spec; neither `--vcf`/`--download` or neither
  GenCC option -> prints usage, returns 2 (do not let argparse's own `SystemExit(2)` be the
  only path: use `ap.error`-free manual checks and return 2); missing input file -> 2;
  BuildError / `gzip.BadGzipFile` / `OSError` on read -> 1 with message on stderr; 0 on
  success. `--out` default `config.clinvar_db_path()` (import `mcp_server.config` lazily
  inside `main` so the module imports without the package on the path).
- Prints: release date, records read, kept, each drop count, counts by `sig_class` and by
  stars, `ref_is_variant_records`, GenCC rows kept and gene coverage, size of output.
- `meta` rows exactly as spec: `clinvar_release, source_file, built_at, schema_version='1',
  gencc_run_date, ref_is_variant_records, n_variants, n_by_stars (JSON)` plus the per-rule counts.

Check (no dependency on later steps): `$PY build_clinvar.py` with no args exits 2 and prints usage; `$PY -c "import build_clinvar"` imports cleanly. The builder's unit tests are written in Step 4.

### Step 4. `tests/test_clinical_variants.py` part A (builder, ACMG file, star mapping)

Created now, grown through Step 7. Builder fixtures: helper `make_vcf(records, header_overrides)`
writes a small `.vcf.gz` into a temp dir; helper `make_gencc(rows)` writes a TSV with the
GenCC "new format" column names. Cases per spec "Builder/catalog (hermetic)" and "Star
mapping": every review-status string from `research.md` §3 (read the list from there) incl.
`no_classification_for_the_single_variant` and the conflicting one; unknown string -> exit 1
and an existing catalog byte-identical afterwards; rules 1-5 one case each (NT_ contig, ALT
`.` incl. the `ref_is_variant_records` counter, `Conflicting...`, `risk_factor`-only,
`Pathogenic,_low_penetrance`, suffix terms/`other_terms`, ORIGIN 2 dropped / 3 kept /
absent kept); `MT` -> `chrM`; conditions with equal and unequal counts, MONDO/MedGen
extraction; GenCC filter matrix (Moderate kept, Limited dropped with a weird MOI title not
raising, `Unknown` MOI dropped, unknown title on Strong raises -> exit 1, gene not in
catalog dropped, strongest-strength merge, `MONDO:` vs other curie); header failures (wrong
reference, missing INFO id, bad fileDate); idempotent re-run yields identical rows; failed
run leaves old file and no `.tmp`; exit codes 0/1/2; `meta.clinvar_release`.

md5 cases (hermetic, no network): (a) local `--vcf` with a wrong sibling `<vcf>.md5` exits 1 and an
existing catalog at `--out` is byte-identical afterwards; (b) local `--vcf` with a correct sibling
`.md5` builds (exit 0); (c) local `--vcf` with no sibling `.md5` builds, the check being skipped;
(d) download path: `urllib.request.urlopen` patched (`mock.patch('build_clinvar.urllib.request.urlopen')`)
to serve fixture VCF/GenCC bytes and a deliberately mismatching `.md5` body -> exit 1, old catalog
untouched; the same with a matching `.md5` -> exit 0. The test asserts the patched `urlopen` was
called, so a real network call cannot occur silently.

ACMG file tests: exactly 84 distinct genes; `rule` and `inheritance` in closed sets;
`specific_variant_homozygous` is HFE only and carries complete `variant`; the five
rule-to-gene groupings above. Part C spec test 5 fixture (`Pathogenic/Pathogenic,_low_penetrance|risk_factor`)
also asserts the stored/returned `significance == "Pathogenic"` (sig_class `P`, `low_penetrance` true), not `P/LP`.

Check: `$PY -m unittest tests.test_clinical_variants` green.

### Step 5. `mcp_server/clinical.py`, layer 1: pure logic

Module header imports: `from .tools import tool_guard, _low_confidence, _looks_like_wgs,
_has_table, _has_columns, _meta_values, _stored_stats, _variant_stats, _sex_check, _fold_stats,
_LIVE_NOTE, _PAR_GRCH37`, `from .schemas import Capped, CallQuality, ErrorOut`, `from .errors
import GenoscopeError, NotFound`, `from .app import mcp`, `from . import config`. (All
verified to exist in `tools.py`: `tool_guard` l.117, `_has_table` l.185, `_has_columns` l.190,
`_PAR_GRCH37` l.2225, `_variant_stats` l.2236, `_fold_stats` l.2275, `_sex_check` l.2330,
`_LIVE_NOTE` l.2388, `_meta_values` l.2393, `_stored_stats` l.2403, `_low_confidence` l.2627,
`_looks_like_wgs` l.3272.) `_alleles_match` is not imported.

Contents:

- Fixed text constants: `STATEMENT`, `CANNOT_SEE` (5 items), the 10 `INTERPRETATION_TEXT`
  strings (verbatim from the spec), `CAVEAT_TEXT` (one sentence per caveat token, none
  containing "carrier"), `RULE_NOTES` (one sentence per ACMG rule, none containing
  "carrier"), `REVIEW_STATUS_PLAIN` (one phrase per star level 1-4), `SENSITIVE_GENES`
  (frozenset, rationale comment: BRCA1, BRCA2, the 12 neurodegeneration genes, legacy `GBA`),
  `SENSITIVE_NOTE`, the D14 fixed note, `SOURCE_NOTE` template.
- `_load_acmg()` cached by `(path, mtime)`: validates per spec; never raises; returns an
  `Acmg` object (`genes: dict`, `version`, `citation`) or `None` (degraded) and logs an error
  (logger `genoscope.acmg`). `ACMG_PATH` module constant so tests can inject a corrupt file
  (as `tools._PANEL_PATH` does).
- `acmg_rule_met(rule, gene_entry, finding_ctx)` -> `True | False | None` for each of the 8
  rules, `ctx` carrying consequence set, zygosity, chrom/pos/ref/alt, `has_partner`.
- `parse_gt(gt)` -> `(zygosity, caveats)` or `None` (not a finding) plus a `nocall` flag for
  the "no-call genotype" note: implements the spec table (`1/1`, `0/1`, `1/0`, haploid `1`,
  `./1` / `1/.` half_call, `1/2` heterozygous + `multi_allelic_gt`, `0/2`, `2/2`, `./.`,
  `0/0`, `./0`, `0/.` -> none). `|` and `/` separators.
- `chrom_class(chrom, pos)` (`X`/`Mt`/`A`, using `_PAR_GRCH37["X"]`), `apply_sex(zygosity,
  chrom_class, male)` (hemizygous rewrite, `x_het_in_male` caveat).
- `compute_modes(finding_genes, gencc_rows, acmg)` -> `(M, G, inheritance_list)` per step 8
  (ACMG genes contribute only the bundled inheritance to `M`; GenCC condition-level modes
  listed with `source gencc_condition` but kept out of `M`; gene-level fallback only when all
  of the gene's GenCC rows agree; `G` = all GenCC modes union ACMG).
- `interpret(cclass, zygosity, M, G, has_partner, low_penetrance)` -> token: rows 1-10 in
  order, with `M_dom`, `mixed` defined as in the spec. `INTERPRETATION_TEXT[token]`.
- `caveats_for(...)` in the fixed order of the spec; `common_variant` at `max(af) >= 0.01`.
- `sort_key(finding)` per Ordering (chrom order list `chr1..chr22, chrX, chrY, chrM`).
- `held_back_call(base_kwargs, change)` and `page_call(...)` implementing the construction
  rule (non-default values in order `gene, acmg_only, min_stars, include_sensitive`; strings
  single-quoted; the three worked examples plus the paging example are test vectors).
- Review-status words: `review_status` from catalog is already the space form; capitalise
  nothing.

Tests (part B, same test file): spec tests 15 (rule unit cases incl. LMNA
missense-only null / missense+truncating true, TTN `nonsense`, `stop_gained`, frameshift,
missense false), 17 (0.0099 vs 0.01), 21 (cross-product totality; "carrier" only under row 8;
the specified special cases), the "carrier absent from all other constants" test, 24's
`parse_gt` cases, 26's string vectors (plus a lower-case vector: `gene='hfe'` yields `held_back_call`/`page_call` text containing `gene='hfe'`, never `'HFE'`; string construction only, the 'matching still finds HFE' half needs the pipeline and is a Part C test in Step 6), 28's key totality, corrupt/missing ACMG file returns
degraded without raising and without raising at import, 84 genes.

Check: green.

### Step 6. `mcp_server/clinical.py`, layer 2: models, pipeline, tool

- Models (Pydantic, `Capped` subclass `ClinicalVariantsOut` with `LIST_FIELD="findings"`,
  `COUNT_FIELD="returned"`): `ClinicalGene`, `ClinicalCondition`, `ClinVarRef`, `InheritanceEntry`,
  `ClinicalFinding` (no `by_id_hint`), `HeldBack`, `AcmgSummary`, `Filters`, `SexCheckOut`
  (`inferred` only), `ClinicalVariantsOut`; fields exactly as in the spec's response model.
- `_clinical_variants(min_stars, gene, acmg_only, include_sensitive, limit, offset)` sync worker:
  1. Validation (`min_stars` 1-4, `limit` 1-25, `offset >= 0`; `gene` trimmed, blank -> None)
     raising `GenoscopeError` naming the range. Two forms of `gene` are kept: `gene_raw` (the caller's trimmed
     original, case preserved) and `gene_key` (`gene_raw.upper()`). `gene_key` is used only for catalog
     matching and the `SENSITIVE_GENES` test. `held_back_call`/`page_call` receive `gene_raw`
     (`gene='hfe'` stays `'hfe'` in every call string, per the spec's 'as the caller gave them,
     trimmed'), and `filters.gene` echoes `gene_raw` too (the only permitted mention of a sensitive
     symbol, per the spec). ACMG loaded; `acmg_only` with ACMG
     degraded -> `GenoscopeError`.
  2. Open genome (`connect_ro("genome")`), open catalog (`connect_ro("clinvar")`) with the two
     error mappings (NotFound re-raised with entity `clinvar`, message and suggestion from the
     spec; `sqlite3.DatabaseError`, missing tables `variants/variant_genes/variant_conditions/
     gencc/meta`, or no `meta.clinvar_release` -> base `GenoscopeError(entity="clinvar")`).
     Close catalog connection, then `ATTACH ? AS c` on the genome connection with the bound
     parameter `file:<catalog path>?mode=ro` (URI; never format the path into the SQL). This
     works on the `connect_ro` (`uri=True`) connection and the attachment is read-only.
  3. One join query (see Approach; written with `CROSS JOIN` exactly as there, never plain
     `JOIN`) selecting genome `rowid, chrom, pos, rsid, ref, alt, gt`
     (+ `dp, gq, filter` per `_has_columns`) and catalog `id, variation_id, allele_id, rsid,
     sig_class, low_penetrance, other_terms, review_status, stars, consequence, af_*`; order by
     genome `rowid`.
  4. Python pass: `parse_gt`; first ALT-carrying genome row per catalog `id`; count no-call
     matches (the count is computed here, over all `stars >= 1` matches before any `gene`/
     `acmg_only` narrowing, so it is global and cannot vary with a sensitive gene's content); merge duplicate-location records (primary: most stars, then lowest
     `variation_id`; union genes/conditions; `also_variation_ids`).
  5. Sex check iff a non-PAR chrX match with `stars >= 1` exists (before any gate): mirror
     `tools._genome_summary` (`_meta_values`, `_stored_stats`, fall back to `_variant_stats` with
     `_LIVE_NOTE` in notes, `_fold_stats`, `_sex_check(sx, meta.get("subject_sex"))`, use
     `.inferred`). Wrapped so a sex-check failure degrades to "not computed" with a note
     rather than failing the tool.
  6. Batched enrichment: `variant_genes`, `variant_conditions`, and `gencc` for all genes
     involved, using `IN (?,...)` chunks of 500 to stay under SQLite's variable limit.
  7. Per finding: condition names `not_provided` / `not_specified` (as stored by the builder) are rendered as "condition not specified" in `ClinicalCondition.name`, and such a finding carries the `condition_not_specified` caveat (in `caveats_for`'s fixed order); zygosity/sex rewrite, modes `M`/`G`, call quality via
     `CallQuality(dp, gq, filter, low_confidence=_low_confidence(...))`, ACMG fields per gene,
     `acmg_reportable`.
  8. Partners (same-gene, distinct `(chrom,pos,ref,alt)`, `stars >= 1`) computed over all
     matches before gates; this feeds `interpret`, ACMG `two_*`/`xl_not_single_het` rules,
     `partner_below_min_stars`, `partner_call_low_confidence`, `partner_not_shown`.
     `same_gene_partners` lists primary variation ids, excluding hidden findings while the
     sensitive gate is closed.
  9. Gates in the spec precedence: `gene`/`acmg_only` narrowing (uncounted); sensitive gate
     (counted at any star level); stars gate (counted). 0-star never fetched (D15).
     **D14 override:** when `gene` is in `SENSITIVE_GENES` and `include_sensitive` is false,
     return no findings, `held_back.sensitive_genes = 0` and no `sensitive_genes_call`, plus
     the fixed D14 note (string identical whether or not a finding exists, naming only the
     caller's own `gene` argument value via `filters`, with the `include_sensitive=True` hint);
     the stars bucket is also not computed for that query (so no count leaks). On this path
     the zero-finding note ('no matching P/LP ClinVar variants at >= N stars') and the 'no
     ClinVar P/LP records for gene X in this catalog' note are both suppressed (the first reads
     as 'none found', which the spec forbids; the second varies with catalog content). The only
     gene-specific note is the fixed D14 note, and the response-level `next` carries no
     held-back calls (paging call also absent, as there are no findings). With
     `acmg_only=True` and no sensitive `gene`, the hidden count stays as the spec says. The
     hard rule: no code path may produce a count derived from sensitive findings when `gene`
     names a sensitive gene (tested in D14 tests below). `acmg_only` (D16) keeps rule-not-met
     findings; rule-met sort first.
  10. Counts after gates: `total_matches`, `acmg.reportable_findings` on shown findings only.
      Sort, page, build `next` (held-back calls, paging call, max 3 entries) and per-finding
      `next` (`query_variant(rsid='rsN')` or `query_variant(chrom='chrN', pos=P)`).
  11. Notes (skip the zero-finding and absent-gene notes on the D14 path, see 9; the no-call note uses the
      global count from 4 (all `stars >= 1` matches, before narrowing) and is additionally omitted on
      the D14 path, so a `./.` at a BRCA2 site cannot change that response): source
      citation (once), zero-finding wording that distinguishes "none at >= N
      stars" from "more behind the gates", no-call count note, non-WGS note
      (`_looks_like_wgs(conn)` false), no-GenCC-data note, ACMG-degraded note, live-stats note.
  12. Close both attachments/connections in `finally`.
- Registration: `@mcp.tool() @tool_guard async def clinical_variants(...)` calling
  `asyncio.to_thread(_clinical_variants, ...)`. Docstring per spec: opens "Use when", <= 1,500
  normalised chars, every `name(arg=...)` real. Draft the docstring and run
  `tests/test_steering_text.py` immediately.
- `mcp_server/server.py`: one line `from . import clinical as _clinical  # noqa: E402,F401`
  after the `tools` import.

Tests (part C): spec tests 1-14, 16, 18, 19, 20, 22-28, 12b, and new D14/D15/D16 tests:
- D14: `clinical_variants(gene='BRCA2')` (include_sensitive false) over five worlds: a 2-star
  BRCA2 finding, only a 1-star BRCA2 finding, no BRCA2 finding, BRCA2 absent from the
  catalog, and a BRCA2 catalog site whose genome row is `./.` (a no-call). The full serialised
  responses (`model_dump_json`) must be byte-identical across all five, with NO fields excluded
  from the comparison (do not "fix" a failure by dropping fields). Two fixture rules make this
  deterministic, and both are mandatory: (a) every world's catalog is built with the same pinned
  `built_at` (via `build_catalog(..., built_at=...)`), the same `clinvar_release` (same `##fileDate`)
  and the same GenCC `submitted_run_date`, because the response carries `catalog_built_at`,
  `clinvar_release` and `gencc_run_date` and the BRCA2-absent world needs a second catalog build;
  (b) every world's catalog contains at least one non-sensitive gene (e.g. HFE) with a GenCC row, so
  the 'no GenCC inheritance data in this catalog' note is absent in all five rather than only in the
  BRCA2-absent world. Also assert the response text contains no phrase like 'no matching' (case-insensitive),
  `held_back` zero, and `next` empty. With
  `include_sensitive=True` the finding appears; `gene='brca2'` lower-case also gated.
- Condition not specified: a fixture record with CLNDN `not_provided` renders its condition name as
  "condition not specified" and the finding carries the `condition_not_specified` caveat; a record
  with a real condition name has neither (docstring: the spec requires the tool, not the builder, to
  make the placeholder readable and flag it).
- Lower-case `gene` (moved from Step 5): `gene='hfe'` still finds HFE through the pipeline, while the
  `next` call strings keep `gene='hfe'`.
- D15: a 0-star match never appears in any count, note or `next`.
- D16: `acmg_only=True` includes a single MUTYH het labelled `acmg_rule_met=false`, sorted
  after rule-met findings.
Fixture world: helper `build_world(tmp, genome_rows, vcf_records, gencc_rows, stored_stats=None,
extra_meta=None)` writes a genome `result.sqlite` (schema from `tests/test_summary_hooks.py`
line ~70-85 with `idx_variants_pos`, `meta` table, optional `dp/gq`), builds the catalog via
`build_clinvar.build_catalog`, and a context manager sets `GENOME_DB`, `CLINVAR_DB`,
`GENOSCOPE_USAGE_LOG=off` and restores them (style of `tests/test_discover.use`). For the
sex-check tests (spec 12, 12b) patch the names where `clinical.py` looks them up:
`mock.patch('mcp_server.clinical._variant_stats')` (and `mcp_server.clinical._stored_stats`
if the stored path is also guarded), because Step 5 imports them by name
(`from .tools import _variant_stats, _stored_stats, ...`) so patching `mcp_server.tools.*`
would not affect clinical.py and the 'not computed' test would pass vacuously (CLAUDE.md
rule 8). 'Not computed when no chrX finding exists': patched function must not be called.
Positive control in the same test class: with a non-PAR chrX match and no stored stats, the
patched `clinical._variant_stats` is called (assert_called). The 'not computed' tests use a
side_effect that raises so a live scan fails loudly. The
corrupt-ACMG tests are listed explicitly below and patch `clinical.ACMG_PATH`. For the sensitive-symbol scan use a
`re.search(r'\b(BRCA1|...)\b', response_json)` over the serialised response. For test 12 the
male stored stats come from a minimal `genome_summary_stats` JSON built via
`tools._variant_stats` on a fixture genome with enough chrY rows (or by directly crafting the
stats dict and storing it with the matching `row_count`/`STATS_VERSION`).

Additional Part C tests (each docstring states why):
- **ACMG degraded state through the tool** (patch `clinical.ACMG_PATH` to a corrupt file, and a
  missing file): findings are still returned; every `genes[]` entry has `on_acmg_list`,
  `acmg_inheritance`, `acmg_rule`, `acmg_rule_met`, `acmg_rule_note` all null; `acmg_reportable` is
  false on every finding; top-level `acmg` is null; `notes` contains exactly 'the ACMG list could
  not be loaded; ACMG status is not shown'; `acmg_only=True` returns a structured error (not an
  exception escaping `tool_guard`); an ACMG AR gene (e.g. MUTYH) with AR-only GenCC data still gets
  its interpretation from GenCC alone.
- **No `dp`/`gq` columns:** a genome table without them gives `call.low_confidence == false`,
  `dp`/`gq` null and no `low_confidence_call` caveat.
- **Empty `gencc` table:** findings are returned with the 'no GenCC inheritance data in this
  catalog' note and `inheritance_not_determined` (or the ACMG-derived token for an ACMG gene).
- **`gene` filter:** a non-sensitive `gene` absent from the catalog gives zero findings plus the
  'no ClinVar P/LP records for gene X in this catalog' note; matching is case-insensitive and
  whitespace-trimmed (`gene='  hfe '` finds HFE); blank/whitespace `gene` is treated as None.
- **Response-cap shedding** (low `GENOSCOPE_MAX_RESPONSE_CHARS`): `truncated` is set,
  `statement`/`cannot_see`/`held_back` intact; a single oversize finding yields `response_too_large`
  whose text contains no sensitive symbol and no `include_sensitive=True`.
- **Non-WGS note** is present on a small fixture genome.
- **No-call note is global:** with `gene='HFE'` the 'N catalog sites had a no-call genotype' count
  still includes no-call sites in other genes (it is computed before narrowing).

Add an `EXPLAIN QUERY PLAN` test (run on the attached connection with the production SQL
constant, so the forced `CROSS JOIN` order applies) asserting the plan detail contains
`SEARCH gv USING INDEX idx_variants_pos` and that no detail row matches `SCAN gv` (guards the
performance requirement without timing). Add a test that the ATTACH is read-only (a write to
`c.variants` raises).

Check: new test module green; `tests/test_steering_text.py` unmodified and green.

### Step 7. Docs

- `DEPLOY.md`: short note near the seeding section (after the `snpedia.db` gzip block):
  build locally with `python build_clinvar.py --download --download-gencc`, `gzip -k
  data/clinvar.db`, `put data/clinvar.db.gz /data/data/`, gunzip on the box, rebuild to
  refresh, file is public data with nothing about any person.
- `specs/mcp.spec.md`: add row 7 `clinical_variants` to the §8 tool table (source
  `result.sqlite` x `data/clinvar.db`, local) and a short own-words subsection under §8
  implementation notes. Do not edit §17's `lookup_clinvar` row (other section; mention in the
  hand-back that it is now partly superseded).

### Step 8. Real-data run (once, scratch only)

- Downloads under `/tmp/claude-1000/s/470482332199/scratchpad/dl/clinical-variants/` (never in
  the repo): `build_clinvar.py --download --download-gencc --workdir <that dir> --out
  <scratch>/clinvar.db` (out also in scratch, not in `data/`, so the repo stays clean; `data/`
  is not committed anyway, check `.gitignore`).
- Collect: release date; rows kept; counts by `sig_class` and stars vs `research.md` §2.4
  (about 368.6k rows; stars 0/1/2/3/4 about 29.6k/232.8k/92.9k/13.0k/23); per-rule drop counts
  (`dropped_somatic` vs 1,126, ALT `.`); distinct `MC` names with counts for TTN and LMNA
  P/LP records (query the built `variants`/`variant_genes`) to confirm the truncating
  (`nonsense` vs `stop_gained`) and missense sets, adjust `_TRUNCATING` if the data disagrees;
  GenCC rows kept and the share of catalog genes with GenCC data; file size; the HFE C282Y
  check (`chr6:26093141 G>A` present, `sig_class = 'P'` with `low_penetrance = 1`: per spec Part 1
  rule 3 a `low_penetrance` term maps to its base class and `P/LP` arises only when both a Pathogenic
  and a Likely_pathogenic term are present, so `Pathogenic/Pathogenic,_low_penetrance` is `P`, not
  `P/LP`; a mismatch with this is a data/coordinate question, not a reason to change `classify()`). If the
  coordinates are wrong, fix `acmg_sf.json` from the catalog and say so.
- Smoke-run the tool against the real catalog with a tiny synthetic genome (no real genome is
  available): confirms join, enrichment and time on a full-size catalog.
- Delete downloaded files > 5 MB afterwards (including the scratch `clinvar.db`).

### Step 9. Full verification

Run both commands in "Testing". Fix until green with zero skips.

## Testing

Existing coverage that must stay green: `tests/test_steering_text.py` (docstring rules and
tool list), `tests/test_discover.py`, `tests/test_summary_hooks.py`, `tests/test_tools.py`,
`tests/test_usage.py` (usage logging covers the new tool through `tool_guard`).

New: `tests/test_clinical_variants.py` as itemised in Steps 4-6 (spec tests 1-28 incl. 12b and
the builder, star-mapping and ACMG-file groups, plus D14-D16 tests). Each test docstring
states why the behaviour matters.

Commands (zero skips, baseline 425 OK and upload 6/6):

```
GENOSCOPE_USAGE_LOG=off /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python -m unittest discover -s tests
GENOSCOPE_REQUIRE_AUTH=0 /tmp/claude-1000/s/470482332199/scratchpad/new/bin/python tests/test_upload.py
```

Quick loop: `GENOSCOPE_USAGE_LOG=off $PY -m unittest tests.test_clinical_variants -v`.

## Verification (end to end)

1. Hermetic: both commands above green; test count reported (baseline 425 plus new).
2. Builder: Step 8 real run, counts reported against research §2.4, size reported.
3. Tool: with `CLINVAR_DB` pointing at the real build and a small synthetic `GENOME_DB`
   containing HFE C282Y het/hom, a MUTYH het, a BRCA2 variant, chrX hom with male stored stats,
   call `clinical_variants` via `asyncio.run(...)`: confirm interpretation tokens, held-back
   calls (default, `min_stars=1`, `include_sensitive=True`), gating, ordering, response size
   under the cap, and `mcp.list_tools()` lists the tool with a valid description.
4. Missing catalog: unset `CLINVAR_DB` to a nonexistent path -> structured `not_found`, no crash.
5. Orchestrator (not this stream): timing on the production 4.87M-row genome.

## Risks

- **Join cost.** A plain `JOIN` let the planner scan the genome table (reproduced). Mitigation:
  the production SQL uses `FROM c.variants cv CROSS JOIN main.variants gv ON ...`, which forces
  catalog-first order, plus the `EXPLAIN QUERY PLAN` test asserting `SEARCH gv USING INDEX
  idx_variants_pos` and no `SCAN gv`.
- **ATTACH on a read-only URI connection.** `connect_ro` opens with `uri=True`; ATTACH with a
  `file:...?mode=ro` URI relies on that. Verified in Step 6 tests; fallback is a second
  connection with per-chromosome probing (same results, more code).
- **Response size.** Findings carry many fixed-text fields; `Capped` sheds trailing findings
  and a single oversize finding hard-errors. Mitigation: fixed-sentence caveat list kept short;
  the shedding and `response_too_large` paths are tested in Step 6 (Additional Part C tests).
- **Sensitive-gene leakage** (largest product risk). Counts, ids (`same_gene_partners`,
  `also_variation_ids`), `acmg.reportable_findings`, `next`, notes and the oversize error path
  must never derive from hidden findings. Mitigation: a single "visible set" computed once;
  everything response-level derived from it; the whole-symbol scan test and D14 identity test;
  `also_variation_ids` of a visible merged finding is a duplicate-location id and carries no
  extra gene info (merged records share location, so they share the gene set only in
  practice; merging unions genes, so a merged record with a sensitive gene is treated as
  sensitive as a whole).
- **ACMG HFE coordinates from memory.** Verified in Step 8; wrong coordinates would silently
  make `acmg_rule_met` false for C282Y homozygotes. Test asserts the shipped JSON matches the
  coordinates used in the fixture; real-data check is in the hand-back.
- **TTN/LMNA consequence names** may differ from the assumed set; Step 8 checks the real data.
- **ClinVar format drift** (new review-status strings, INFO fields). The builder fails loud
  (exit 1) rather than guessing; the existing catalog stays untouched.
- **Large VCF performance** (4.6M lines). Stream with per-line `split("\t")`; parse INFO only
  for rows that pass the cheap contig/ALT checks; batch inserts. Target a few minutes.
- **Interpretation correctness** is the product's main honesty risk; the table is implemented
  as one pure function with an exhaustive cross-product test.

## Open questions

OPEN QUESTION: D14 says a direct `gene=<sensitive>` query returns no count, and says that
with `acmg_only=True` "the hidden count stays as specified". The plan reads this as: the D14
silent path applies whenever `gene` names a sensitive symbol (even with `acmg_only=True`),
and `acmg_only=True` without such a `gene` reports `held_back.sensitive_genes` normally.
Option B (alternative reading): `gene=BRCA2, acmg_only=True` also reports the count, which
leaks existence for a direct query, defeating D14's purpose. The plan keeps A (no count) as
the safer reading; confirm if the owner meant otherwise.

## Deviations

Recorded by the implementer. None changes behaviour the spec or decisions require.

1. **GenCC MOI titles (real data).** The real export writes `Y-linked inheritance` and
   `Digenic inheritance`, not `Y-linked` / `Digenic`. The first real build stopped on
   them (exit 1, as designed); `_MOI_MAP` now maps both to `YL` / `DG` (the spec's own
   titles are kept too). A test covers it.
2. **Scratch `clinvar.db` kept.** Step 8 said to delete it; the orchestrator asked to
   keep it for its real-data check. The VCF and GenCC downloads were deleted.
3. **Condition names.** `not_provided` / `not_specified` are stored exactly as in ClinVar
   (spec: "stored as is"); every other name has underscores turned into spaces. The tool
   renders both forms as "condition not specified". MedGen ids are stored as a CURIE
   (`MedGen:Cnnnn`), like MONDO.
4. **ACMG rules, zygosity.** `two_plp_variants`, `xl_not_single_het` and
   `specific_variant_homozygous` are met by any two-copy class D call (homozygous,
   hemizygous, haploid), not only the string `homozygous`, so the ACMG rule agrees with
   interpretation row 6. `xl_any_plp` is met by every call that carries the ALT,
   `half_call` included.
5. **Partner caveats and the sensitive gate.** `partner_below_min_stars` and
   `partner_call_low_confidence` look only at partners that are shown. A hidden partner
   produces only `partner_not_shown`, so nothing about a hidden finding leaks through a
   caveat. Hidden partners still count for the interpretation and the ACMG rules.
6. **Inheritance details.** A record with no condition uses one null condition, so the
   gene-level fallback still applies. The ACMG entry's `condition` is the ACMG phenotype.
   Duplicate entries are dropped.
7. **Output shapes.** `other_terms` and `molecular_consequence` are lists. The
   `acmg_rule_note` caveat text is the rule note(s) of the gene(s) whose rule is not met.
   `review_status_plain` for 1 star is "a single submitter, using published criteria".
8. **Extra notes.** When stars hold findings back, a note says how many. A zero-finding
   page with held-back counts says "all N matching finding(s) are held back by the
   current settings (see held_back); this is not a negative result" (no "no"/"none").
9. **Capped paging hook.** `ClinicalVariantsOut.cap()` calls `Capped.cap()`. When
   findings were shed, it then rewrites the offset of the paging `next` call to the first
   shed finding. Otherwise following `next` would skip the shed findings. The new offset
   is never larger, so the payload cannot grow after it is measured. This is tested with
   `len(model_dump_json()) <= budget`.
10. **Builder details.** `--vcf` with `--download` (or `--gencc` with `--download-gencc`)
    is a usage error (exit 2). A cheap `"athogenic" in INFO` pre-check skips INFO parsing
    for rows that rule 3 would drop anyway; the counts are unchanged. 4.62M records build
    in about 21 s.
11. **D14 path.** The gene-in-catalog lookup is skipped entirely, in addition to the
    suppressions the plan lists.

### After review (D18–D25; supersedes items 5 and 9)

12. **Sensitive gate.** Hidden findings are counted only on the unfiltered query (D18).
    With the gate closed they take no part in partner detection (D19), so
    `partner_not_shown` is removed. They are also left out of the no-call count and do
    not trigger the sex check.
13. **Partners** pair only through symbols that have a GenCC row or an ACMG entry (D20).
14. **`compute_modes`** now returns `(M, G, inheritance, conflicts)` for D21. It adds a
    `gencc_gene_all_modes` entry for D23.
15. **Capped paging** (replaces item 9). Before measuring, `cap()` adds the paging call
    if the page has none, and drops it afterwards when nothing was shed. It reserves a
    small slack, then rewrites the truncation text to name the returned range at any
    offset.
16. **Per-finding hook.** It uses the rsID form only when the genome row has that rsID.
17. **Catalog checks.** The required columns and `schema_version == "1"` are checked.
    A `sqlite3.DatabaseError` during attach, join or enrich becomes the unknown-build
    error. The catalog schema is unchanged, so no rebuild was needed.
18. **Tests.** The `_oracle` helper is replaced by a hand-written table of 39 cases, plus
    a totality check and a carrier check. Caveat sentences and rule notes are now written
    out as literals in the spec amendments, and the tests pin them (D25).

### Second review (D26, D27)

19. **D26.** A condition name is withheld at the two points where one reaches the output:
    `findings[].conditions[]` (which also drops `mondo` and `medgen`) and
    `findings[].inheritance[].condition`. The second path was found by the response-wide
    scan in the new test, not by reading the code. Withholding can make two inheritance
    entries equal, so they are deduplicated again. Notes, `next` and the truncation text
    carry no condition name, so nothing was added there.
20. **D27.** `_F` holds the raw `dp`/`gq`/`filter`; `_fill_call` builds `CallQuality`
    after the sensitive gate. `_as_count` reads a non-integer `dp`/`gq` as unknown.
    Of the two halves, only coercion is observable end to end today, so the
    "survivors only" half has its own test, which counts `CallQuality` constructions.

### D29, the owner opens the gate by default (this change)

**Deviations: none from what D29 asks for.** Three judgement calls it did not settle,
taken as written rather than silently:

1. **The D25 fixed texts are not reworded.** `SENSITIVE_NOTE`,
   `SENSITIVE_GENE_QUERY_NOTE`, `FILTERED_SENSITIVE_NOTE`, the zero-findings clause and
   `_CONDITION_WITHHELD` all call the gated set "genes that carry a second opt-in". That
   is now true only of a caller who passed `include_sensitive=False` -- which is the only
   caller who ever sees any of these strings -- so each sentence is still accurate in
   context, and leaving them byte-identical keeps D25 pinning and the D14 byte-identity
   proofs meaningful. Flagged to the owner rather than rewritten.
2. **The "no effective prevention" wording went into the tool docstring, not
   `INSTRUCTIONS`.** `INSTRUCTIONS` is pinned at 3,000 characters and the sentence did
   not fit; the docstring had room once "Ask before including sensitive genes" came out.
   The docstring is also the surface every client gets, which `INSTRUCTIONS` is not.
3. **`prompts.ASK_BEFORE_SENSITIVE` is removed**, with the test that pinned it. Its only
   job was the withdrawn second ask. `specs/steering-v2/decisions.md` D8 is amended in
   place to record that its last sentence is withdrawn; that stream's `spec.md` still
   describes two gates and is listed there as stale.

`specs/mcp.spec.md` is also corrected in three places (the gate table row, the
`clinical_variants` paragraph and the `clinical_check` summary): each described a second
opt-in the server no longer has. No test reads that file, so the correction is for the
next reader, not for a check.
