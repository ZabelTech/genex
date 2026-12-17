# Spec: `clinical_variants` tool, ClinVar catalog and ACMG SF list

Status: **draft.** Stream S2 of insight surface v2 (`specs/plans/insight-surface-v2.plan.md`).
Binding inputs: `brief.md`, `decisions.md` (D1-D13, reflected exactly below), and the
verified facts in `research.md` (cited as "research §n").

Additive. One new MCP tool, one new build script, one new public-data catalog
(`data/clinvar.db`), one new bundled JSON, one new module with its own Pydantic models.
Local data only at run time: no network call from the server.

Files:
- New: `build_clinvar.py`, `mcp_server/clinical.py`, `mcp_server/acmg_sf.json`,
  `tests/test_clinical_variants.py`.
- Surgical edits: `mcp_server/config.py` (path function + `_RESOLVE`/`_ENV` entries),
  `mcp_server/server.py` (one import line), `DEPLOY.md` (catalog build note),
  `specs/mcp.spec.md` (own section: tool table row + a short subsection).
- Not touched: `mcp_server/tools.py` and `schemas.py` (helpers are imported as they are;
  see "Reused helpers"), `app.py` (`INSTRUCTIONS`), `prompts.py`, `skills/`, other
  tools' docstrings.

## Goal

Let the person ask "which clinically classified variants do I carry?" and get an honest,
ranked answer from the public ClinVar archive: the pathogenic and likely pathogenic
variants found in their genome, with the condition, the strength of the evidence (stars),
how many copies they carry, how good the call is, what the finding does and does not
mean (carrier versus affected versus unclear), whether the gene is on the ACMG
secondary-findings list and whether the ACMG reporting rule is met. This is the most
valuable and the most sensitive output of the product, so it is a separate tool used only
when the person asks. It never says "you are fine": it states what it cannot see.

## Non-goals

- Showing ClinVar findings in `discover`, grades, `actionability`/`sensitivity` fields
  (stream S7 reads this stream's output).
- Benign, likely benign, uncertain, conflicting records; `risk_factor`-only,
  `drug_response`, `association`, `protective` records; somatic-only records;
  oncogenicity (`ONC*`) and somatic clinical impact (`SCI*`) fields.
- Copy-number and structural variants, repeat expansions (Huntington's), risk alleles
  such as APOE e4 (not P/LP in ClinVar).
- Reference-is-variant records (`ALT` is `.`; D3), including factor V Leiden.
- Our own variant classification (ACMG/AMP criteria). The tool reports ClinVar's
  aggregate classification, nothing more.
- Instructions, prompts, skill text (S8), tool-docstring edits to other tools.
- OMIM, ClinGen gene-validity data (D4: GenCC only).
- Automatic catalog updates, a pinned release (D10).

## Current behaviour (grounded)

- No tool reports ClinVar classifications. The only ClinVar text is a stale snapshot
  inside some SNPedia pages.
- The genome (`result.sqlite`, table `variants(chrom, pos, rsid, ref, alt, qual, filter,
  gt, dp, gq, info)`) is GRCh37, `chr`-prefixed, plus strand, normalised
  (`bcftools norm -f ref -m -any`), non-reference PASS calls only, indexed on
  `(chrom, pos)` (`webapp.py` `idx_variants_pos`). `rsid` can be missing or merged, so
  the join is by position and alleles (research §1).
- `discover` builds a `CallQuality(dp, gq, filter, low_confidence)` per item from
  `_low_confidence(dp, gq, filt)` (`_DP_MIN = 10`, `_GQ_MIN = 20`). Missing measurements
  have NULL values in the required `dp` and `gq` columns.
- `genome_summary` stores `genome_summary_stats` in the genome's `meta` and has a live
  fallback; `_sex_check(sx, recorded)` returns `SexCheck.inferred` in
  `{"male","female","undetermined",None}` (`tools.py`, uses `_PAR_GRCH37`).
- `config.connect_ro(label)` opens a catalog read-only and raises `NotFound` (a
  `GenoscopeError`) when the file is missing; `tool_guard` turns that into a structured
  `ErrorOut`. Catalog precedents: `build_pop_freq.py`, `build_genome_summary.py`.
- Small curated JSON precedent: `mcp_server/traits_panel.json` (validated at load, never
  raises at import).
- 0 of 4,621,954 ClinVar GRCh37 records have a comma in `ALT`; indels are already
  left-aligned; contigs have no `chr` prefix and use `MT` (research §2.2).

## Part 1. Catalog: `build_clinvar.py` -> `data/clinvar.db`

### CLI and exit codes

```
build_clinvar.py [--vcf PATH | --download] [--gencc PATH | --download-gencc]
                 [--out data/clinvar.db] [--workdir DIR]
```
- Stdlib only (`gzip`, `csv`, `sqlite3`, `urllib.request`, `hashlib`). The VCF is streamed
  line by line from the `.gz`; it is never fully decompressed or loaded.
- `--vcf` is a local `clinvar*.vcf.gz`. `--download` fetches
  `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz` and its `.md5` to
  `--workdir` (default: a new temporary directory, removed on exit; never inside the
  repo) and fails (exit 1) when the md5 differs. A local `--vcf` is md5-checked only when
  a sibling `.md5` file exists. Neither `--vcf` nor `--download` given: exit 2 with usage.
- `--gencc` is a local GenCC "new format" TSV; `--download-gencc` fetches
  `https://search.thegencc.org/download/action/submissions-export-tsv?format=new`.
  Neither given: exit 2. (GenCC is required; D4 depends on it.)
- `--out` defaults to the same path `config.clinvar_db_path()` returns.
- Exit codes follow `build_pop_freq.py`: **0** built, **1** runtime failure (download or
  md5 failure, unreadable gzip, unknown review-status string, header mismatch, GenCC
  columns missing, zero rows kept), **2** usage or missing input file.
- Idempotent: builds into `<out>.tmp` and replaces `<out>` atomically (`os.replace`) only
  on success; a failed run leaves any existing catalog untouched and removes the temp
  file. Re-running with the same inputs yields the same rows.
- Prints what it did: release date, records read, rows kept, rows dropped by each rule,
  counts by significance class and stars, GenCC rows kept, output size.
- Public data only; nothing from any genome is read or sent.

### Header checks (fail loud, exit 1)

- `##fileDate=` present and `YYYY-MM-DD`; this is the release date (D10).
- `##reference=GRCh37` (or the header carries `GRCh37`); anything else fails.
- INFO ids the builder reads must be declared in the header: `ALLELEID, CLNSIG, CLNREVSTAT,
  CLNDN, CLNDISDB, GENEINFO, MC, ORIGIN, RS, AF_ESP, AF_EXAC, AF_TGP`; a missing one fails
  with its name (the file format changed, do not guess).

### Row selection (applied per VCF record, in this order; each drop is counted)

1. **Contig.** `1`-`22`, `X`, `Y` become `chr<N>`; `MT` becomes `chrM`; any other contig
   (the 8 NT_/NW_ records) is dropped (`dropped_contig`).
2. **ALT is `.`** dropped (`dropped_ref_is_variant`; D3). Rules 3-5 are still evaluated
   on such a record, only for a counter: when they would have kept it, it is counted in
   `meta.ref_is_variant_records`. The count is informational (print-out and `meta`); the
   fixed `cannot_see` text carries no number.
3. **CLNSIG.** Absent: dropped. Otherwise split on `|`; the first segment is the primary
   classification, the rest are suffix terms. Split the primary on `/` into terms. Keep
   iff every term is one of `Pathogenic`, `Likely_pathogenic`,
   `Pathogenic,_low_penetrance`, `Likely_pathogenic,_low_penetrance` (D2). Anything else
   (`Conflicting_classifications_of_pathogenicity`, `risk_factor`, `drug_response`, ...)
   is dropped (`dropped_significance`). Suffix terms never decide inclusion (D2) and are
   stored (`other_terms`).
   `low_penetrance = 1` iff any kept term contains `low_penetrance`. `sig_class` is `P`,
   `LP` or `P/LP` (any `low_penetrance` term maps to its base class; both present gives
   `P/LP`).
4. **Origin.** `ORIGIN` is a bit-sum. Dropped (`dropped_somatic`) iff bit 2 (somatic) is
   set and none of the bits 1, 4, 8, 16, 32, 64, 128 is set. Absent `ORIGIN` keeps the
   record (D9). Expected about 1,126 (research §2.4, which counted `ORIGIN == 2`); report
   the actual and the difference.
5. **Review status to stars.** From `CLNREVSTAT` (germline), exactly:

   | CLNREVSTAT | stars |
   |---|---|
   | `practice_guideline` | 4 |
   | `reviewed_by_expert_panel` | 3 |
   | `criteria_provided,_multiple_submitters,_no_conflicts` | 2 |
   | `criteria_provided,_single_submitter` | 1 |
   | `criteria_provided,_conflicting_classifications` | 1 |
   | `no_assertion_criteria_provided` | 0 |
   | `no_classification_provided` | 0 |
   | `no_classifications_from_unflagged_records` | 0 |
   | `no_classification_for_the_single_variant` | 0 |

   (Underscores for spaces in the VCF; the stored `review_status` is the space form.)
   Any other string, including the older `criteria_provided,_conflicting_interpretations`
   and `no_interpretation_for_the_single_variant` if ever seen: exit 1 naming the string
   (research §3). A P/LP record cannot be "conflicting" in practice; the row is kept as 1
   star if it occurs.
   0-star rows are stored (D8: the catalog holds the D2 set, about 369k rows) but the tool
   never returns them (D1).

### Catalog schema

```
meta(key TEXT PRIMARY KEY, value TEXT)
  clinvar_release        'YYYY-MM-DD'  (VCF ##fileDate)
  source_file            file name as read
  built_at               ISO-8601 UTC
  schema_version         '1'
  gencc_run_date         max(submitted_run_date) of the GenCC file used
  ref_is_variant_records count of ALT-`.` records that rules 3-5 would have kept (informational)
  n_variants, n_by_stars (JSON), counts from the print-out

variants(id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER, ref TEXT, alt TEXT,
         variation_id INTEGER, allele_id INTEGER, rsid TEXT NULL,
         sig_class TEXT, low_penetrance INTEGER, other_terms TEXT NULL,
         review_status TEXT, stars INTEGER, consequence TEXT NULL,
         origin INTEGER NULL, af_exac REAL NULL, af_tgp REAL NULL, af_esp REAL NULL)
  INDEX (chrom, pos); INDEX (variation_id)
  -- not UNIQUE on (chrom,pos,ref,alt): ClinVar has duplicate-location records (research §2.1)

variant_genes(variant_id INTEGER, ord INTEGER, symbol TEXT, gene_id INTEGER NULL)
  INDEX (variant_id); INDEX (symbol)           -- from GENEINFO, in file order

variant_conditions(variant_id INTEGER, ord INTEGER, name TEXT,
                   mondo TEXT NULL, medgen TEXT NULL)
  INDEX (variant_id)

gencc(gene TEXT, mondo TEXT NULL, moi TEXT, strength TEXT)
  INDEX (gene); INDEX (gene, mondo)
```
- `chrom` is `chr`-prefixed (`chrM` for MT). `ref`/`alt` upper-cased. `rsid` is `rs<RS>` or
  NULL. `consequence` is the comma-joined unique SO term names from `MC` (for example
  `missense_variant,splice_donor_variant`); `non-coding_transcript_variant` is kept as-is.
- Conditions: `CLNDN` and `CLNDISDB` are `|`-separated and index-aligned. Where the counts
  are equal, row `ord` takes `name` from CLNDN (underscores to spaces) and the
  `MONDO:MONDO:nnnnnnn` (stored as `MONDO:nnnnnnn`) and `MedGen:Cnnnnnnn` ids from the
  same-index CLNDISDB entry (comma-separated `db:id` pairs). Where counts differ, names
  are stored without ids (never mis-aligned ids). Names `not_provided` and
  `not_specified` are stored as is; the tool renders them as "condition not specified".
- Frequencies are ClinVar's own `AF_EXAC`, `AF_TGP`, `AF_ESP` (old; no gnomAD), stored
  raw; no dependency on S1 (D11).
- **GenCC** (`gencc`): from the TSV columns `gene_symbol`, `disease_curie`, `moi_title`,
  `classification_title`, `submitted_run_date`. Keep **only** classification Moderate,
  Strong or Definitive (D4); every other class (Supportive, Limited, Disputed, No Known
  Disease Relationship, Refuted, anything else) is dropped without its MOI being
  inspected. Of the kept-strength rows, drop MOI `Unknown`.
  Normalise `moi` to one of `AD` (Autosomal dominant), `AR` (Autosomal recessive), `SD`
  (Semidominant), `XL` (X-linked, X-linked recessive, X-linked dominant), `MT`
  (Mitochondrial), `YL` (Y-linked), `DG` (Digenic); an unrecognised MOI title on a
  **kept-strength** row exits 1 naming it (on any other row it is ignored). `mondo` is `disease_curie` when it starts with `MONDO:`, else NULL. One row
  per distinct `(gene, mondo, moi)`; `strength` is the strongest classification seen for
  it. Only gene symbols present in `variant_genes` are kept (keeps the file small);
  the build prints GenCC rows kept, and how many of the catalog's genes have any GenCC row.
- CC0 attribution for GenCC and ClinVar citation text are fixed strings in
  `mcp_server/clinical.py` (see "Fixed notes").

### Config

`config.py` gains `clinvar_db_path()`: `os.environ.get("CLINVAR_DB") or
SCRIPT_DIR/"data"/"clinvar.db"`, with `"clinvar"` added to `_RESOLVE` and `_ENV`
(`"CLINVAR_DB"`). Nothing else in `config.py` changes. The catalog is opened read-only
through `connect_ro("clinvar")`. `DEPLOY.md` gets a short note: build locally with
`build_clinvar.py --download --download-gencc`, gzip, `put` to `/data/data/`, gunzip on the
box (same pattern as `snpedia.db`), refresh by rebuilding; the file is public data and
contains nothing about any person.

## Part 2. `mcp_server/acmg_sf.json`

```
{ "version": "3.3",
  "citation": {"text": "Lee K, Abul-Husn NS, Amendola LM, et al. ACMG SF v3.3 list for
      reporting of secondary findings in clinical exome and genome sequencing: a policy
      statement of the ACMG. Genet Med 2025;27(8):101454.",
      "doi": "10.1016/j.gim.2025.101454", "pmid": "40568962"},
  "genes": [ {"gene": "APC", "phenotype": "Familial adenomatous polyposis",
              "inheritance": "AD", "rule": "any_plp", "added": "1.0"}, ... ] }
```
- Exactly the 84 genes of research §4's table. The per-gene `citation` the brief asks for
  is the single top-level `citation` (the same paper for every row), plus `added`.
  Only facts are stored (symbols, phenotype names, inheritance, rule, version added); no
  prose from the paper (research §4 licence position; not legal advice).
- `inheritance` is one of `AD`, `AR`, `XL`, `SD` (LDLR is `SD`; APOB and PCSK9 `AD`).
- `rule` is a closed set:
  - `any_plp`: any P/LP is reportable (all AD genes and LDLR).
  - `any_plp_missense_needs_evidence`: LMNA. P/LP is reportable. `acmg_rule_met` is `null`
    (with the rule note; cardiac evidence is not something this tool can see) iff the
    record's `consequence` contains `missense_variant` and contains no truncating term
    (the TTN set below); otherwise `true`. A record with several MC terms is therefore
    `null` only when missense is the sole kind of change.
  - `truncating_only`: TTN. Met iff `consequence` contains any of `frameshift_variant`,
    `nonsense`, `stop_gained`, `splice_donor_variant`, `splice_acceptor_variant`; else
    false. ClinVar's `MC` field labels SO:0001587 as `nonsense`; `stop_gained` is kept as a
    synonym. The sets are confirmed against real data in the real-data run (below).
  - `two_plp_variants`: AR genes (MUTYH, CASQ2, TRDN, BTD, CYP27A1, GAA, RPE65, ATP7B).
    Met iff the finding is homozygous, or a heterozygous or half-called finding has a
    same-gene partner as defined below. Unknown phase is accepted. A haploid autosomal
    call cannot establish two copies or participate in a pair.
  - `xl_any_plp`: GLA, OTC. Met for hemizygous, homozygous and heterozygous.
  - `xl_not_single_het`: ABCD1. Met iff hemizygous, homozygous, or the same gene has
    a same-gene partner; a single heterozygote is false.
  - `specific_variant_homozygous`: HFE, with a `variant` object `{"rsid": "rs1800562",
    "chrom": "chr6", "pos": 26093141, "ref": "G", "alt": "A", "hgvs":
    "NM_000410.3:c.845G>A"}`. Met iff the finding is that variant (by chrom, pos, ref,
    alt) and homozygous. A single ALT index (`1`) and a heterozygous C282Y are both
    false. **The coordinates are written
    from memory of GRCh37 and must be confirmed against the real build (the record must
    exist in the built catalog with significance `Pathogenic/Pathogenic,_low_penetrance`);
    the implementation reports the check in its hand-back.**
  - Each rule has a fixed one-sentence `rule_note` in code, shown when `acmg_rule_met` is
    false or null.
- **Loader** (`_load_acmg()` in `clinical.py`): validates JSON parse, `version`,
  `citation`, that `genes` has no duplicate symbol, each `rule` and `inheritance` is in
  its closed set, `specific_variant_homozygous` carries a complete `variant`. Resolved
  lazily and cached by `(path, mtime)` like the traits panel; **never raises at
  import**. **Degraded state** (invalid or missing file; an error is logged): findings are
  still returned, with, on every `ClinicalFinding.genes[]` entry, `on_acmg_list`,
  `acmg_inheritance`, `acmg_rule`, `acmg_rule_met` and `acmg_rule_note` all `null`; on
  every finding `acmg_reportable = false`; top-level `acmg = null`; and a `notes` entry
  "the ACMG list could not be loaded; ACMG status is not shown". Inheritance (step 8)
  and ordering run without the ACMG override (the ordering key 1 is constant false).
  `acmg_only=True` then raises `GenoscopeError` (cannot filter by a list that is not
  loaded).
- A test fails if the shipped file does not hold exactly 84 distinct genes (D6).

## Part 3. The `clinical_variants` tool

Module `mcp_server/clinical.py`. Registered with `@mcp.tool()` over `@tool_guard`
(imported from `.tools`), async, work done in `asyncio.to_thread`. Models subclass
`Capped` (`LIST_FIELD = "findings"`, `COUNT_FIELD = "returned"`). One import line in
`server.py`: `from . import clinical as _clinical  # noqa: E402,F401`.

### Reused helpers (imported, not copied)

`tool_guard`, `GenoscopeError`/`NotFound`, `_low_confidence`, `_looks_like_wgs`,
`_has_table`, `_has_columns`, `_meta_values`, `_stored_stats`, `_variant_stats`,
`_fold_stats`, `_sex_check`, `CallQuality` (from `schemas`), `Capped`, `ErrorOut`,
`config.connect_ro`. All already importable; no edit to `tools.py`/`schemas.py` is
planned. If one proves to be not importable (for example a name mangled by a decorator),
make the smallest change that exposes it and say so in the hand-back.
`_alleles_match` is **not** used: it compares genotypes to SNPedia genotypes with strand
logic; here ClinVar is on the plus strand and the match is an exact `(ref, alt)` string
comparison.

### Signature and validation

```
clinical_variants(min_stars: int = 2, gene: str | None = None, acmg_only: bool = False,
                  include_sensitive: bool = True,
                  show_withheld_condition_names: bool = False,
                  limit: int = 10, offset: int = 0)
```
- `min_stars` must be an integer 1-4 (D1); 0 or out of range raises `GenoscopeError`
  naming the valid range. (0-star records are never reported, so 0 is not offered.)
- `gene`: case-insensitive HGNC symbol, whitespace-trimmed; blank is treated as None. It
  matches any gene of a record's gene list. A symbol not present in the catalog is not an
  error: zero findings and a note "no ClinVar P/LP records for gene X in this catalog".
- `limit` 1-25 (default 10), `offset` >= 0; out of range raises `GenoscopeError`
  (same style as `discover`).
- `acmg_only`: keep only findings with at least one gene on the ACMG list, whether or not
  the reporting rule is met (a single MUTYH heterozygote is shown, labelled
  `acmg_rule_met = false`). Not a "default hold-back", so not counted as one.
- `include_sensitive` and `min_stars` are the two gates counted below. Since D29
  `include_sensitive` defaults to **`True`**: an ordinary call returns findings in
  `SENSITIVE_GENES`, and everything the sensitive gate does below happens only when a
  caller passes `include_sensitive=False`.
- `show_withheld_condition_names` (D28): false by default; true shows the condition names
  the D26 redaction withholds, on the findings the response already carries, and does
  nothing else. It holds back nothing, so it is never counted; it is not a gate and never
  changes which findings exist, so it cannot reveal, count or hint at a finding whose own
  gene is in `SENSITIVE_GENES`. `include_sensitive=True` keeps unredacting on its own, so
  the two are not exclusive and this one is redundant once the gate is open. Since D29
  the gate is open by default, so this parameter changes anything only on a call that
  also passes `include_sensitive=False`; it still works there, and its tests say so
  explicitly.

### Algorithm

1. Open the genome (`connect_ro("genome")`; its `NotFound`, `error_type = "not_found"`,
   passes through `tool_guard` as the standard error). Open the catalog with
   `connect_ro("clinvar")` inside a `try`: **catalog missing** (`connect_ro` raises
   `NotFound` with its generic message "clinvar data is not available on this server" and
   suggestion "set $CLINVAR_DB to a valid path") is caught and re-raised as `NotFound`
   (`error_type = "not_found"`, `entity="clinvar"`) with message "the ClinVar catalog is
   not available on this server" and suggestion "build it with `python build_clinvar.py
   --download --download-gencc`, or set $CLINVAR_DB". **Unreadable or unknown build** (a
   `sqlite3.DatabaseError`, missing expected tables, or no `meta.clinvar_release`) raises
   the base `GenoscopeError` (`error_type = "error"`, `entity="clinvar"`), message "the
   ClinVar catalog is unreadable or from an unknown build", same suggestion. The tool
   never returns a partial or empty answer that could read as "no findings".
2. **Join in the database, exactly on `(chrom, pos, ref, alt)`** (ASCII case-insensitive),
   genome side `variants`, catalog side `variants`; never by rsID, never by position
   alone. The query must use the genome's `(chrom, pos)` index (for example `ATTACH` the
   catalog read-only with a URI on the genome connection, or iterate catalog rows per
   chromosome and probe); the Python side never scans the 4.87M-row table. Rows are
   selected for the genome columns `chrom, pos, rsid, ref, alt, gt, dp, gq, filter`.
   Include reference placeholders at the matching chromosome, position and REF
   only for the conflict check in step 4. A placeholder cannot produce a finding.
3. **Genotype.** Parse `gt` (`/` or `|`) into allele indexes. The catalog ALT is index 1 of
   the matched row (the genome is split, `-m -any`, so each row has one ALT).
   - No index 1 present (`0/0`, `./.`, `./0`, `0/.`, or only indexes >= 2 such as `0/2`,
     `2/2`): not a finding. Matches whose `gt` contains a `.` and no index 1 are counted
     in `notes` ("N catalog sites had a no-call genotype and were not assessed").
   - `1/1`: `homozygous`. `0/1`, `1/0`: `heterozygous`. A single allele `1` (haploid):
     `haploid`.
   - **Half-call carrying the ALT** (`./1`, `1/.`): a finding with `zygosity =
     "half_call"` and caveat `half_call` (one copy of the ALT was seen, the other allele
     was not called). It is treated as a single copy (class S below) but never as
     `carrier` (row 8 requires `heterozygous`). It is not rewritten to hemizygous.
   - **Index other than 0/1 alongside the ALT** (`1/2` on an unsplit row): a finding with
     `zygosity = "heterozygous"` (one copy of the matched ALT) and caveat
     `multi_allelic_gt`. `1/1` semantics are unaffected.
   `gt` is returned as stored.
4. **Multi-row sites and duplicate-location records.** Compare observations from a
   single sample separately for each `(chrom,pos,ref,alt)`. Different split ALTs may
   each produce a finding. Repeated ClinVar IDs do not add genome observations. A
   no-call without a called ALT never shadows a callable genotype. Equivalent genotypes
   (ignoring phasing and allele order) count once, retaining the weakest support.

   When a `0/0` or `0|0` row has ALT `.`, `<NON_REF>` or `<*>`, compare it to the
   concrete allele observations. Treat it as a split sibling if DP, GQ and FILTER
   are known and identical to those of a concrete observation. Otherwise include
   it as competing reference evidence. Splitting a gVCF record copies these
   fields, but independent calls can also share the same values.

   If genotype calls disagree, including an explicit reference call versus an ALT,
   use the same quality rule as pharmacogenomics. Every competing row must have known
   `FILTER` and nonnegative integer genotype quality (`GQ`) and read depth (`DP`).
   Exactly one row must have `FILTER=PASS` and simultaneously match both the highest
   GQ and the highest DP across **all** competing rows. A failed filter can never win.
   A tie between PASS rows, disagreement between the two metrics, or missing quality
   data leaves the genotype undetermined. Row order never breaks a tie.

   A winning ALT call follows the usual finding rules, including low-confidence
   checks. A winning reference call produces no finding. An undetermined genotype
   contributes neither a finding nor a same-gene partner. Report separate counts of
   resolved and unresolved conflicts in `notes` after applying the sensitive-gene gate,
   `gene`, `acmg_only` and `min_stars`. Explain which evidence resolved a conflict.
   For an unresolved conflict, explain that the site remains undetermined and omit
   the usual zero-findings message that could imply a negative result.

   **Duplicate-location catalog records** (same `(chrom,pos,ref,alt)` under several
   `variation_id`s, research §2.1) matched by one genome row are **merged into one
   finding**: the primary record is the one with most stars, then lowest `variation_id`
   (its `id`, `clinvar`, `significance`, `stars`, `review_status` are shown); the other
   ids go to `clinvar.also_variation_ids`; `genes` and `conditions` are the ordered
   unions. Gates use the merged finding's `stars`. A merged finding is never its own
   partner.
5. **Strand.** Both sources are plus strand; no flipping, no `_alleles_match`.
6. **Sex-chromosome handling (D12).**
   - chrX, outside the GRCh37 PARs (`tools._PAR_GRCH37["X"]`): if the sex check is
     `male`, `zygosity` is `hemizygous` for a `1/1` or `1` call and the finding carries
     the interpretation `x_linked_hemizygous`; a `0/1` call there is an implausible male
     call and gets the caveat `x_het_in_male`, zygosity left as called (row 4's text is
     sex-neutral for this reason). Sex check
     `female` or `undetermined` or unavailable: nothing changes (zygosity as called). A
     chrX `haploid` call is always worded hemizygous.
   - The sex check comes from `_stored_stats` on the genome's `meta` (as
     `_genome_summary` does) with `_variant_stats` as live fallback, then `_sex_check`;
     `inferred` is used, not the recorded sex. It is **computed iff at least one non-PAR chrX match with `stars >= 1` exists before
     any gate or filter** (partners and the `xl_*` ACMG rules need it even when that
     finding is later held back), to avoid the live scan on the common path. `sex_check`
     is emitted whenever it was computed, including when the only chrX match is held back
     (it carries no gene or condition). When the
     live fallback runs, a note says so (reuse `tools._LIVE_NOTE` wording).
   - chrM: every finding gets caveat `heteroplasmy` ("mitochondrial variants can be
     present in only some copies; a diploid-style genotype may understate or overstate
     the true level"); interpretation `mitochondrial_variant`.
7. **Per-finding enrichment** (from the catalog, one batched query per table for the
   matched `variant_id`s, never one query per finding): genes, conditions, GenCC rows for
   the genes involved.
8. **Inheritance** (D4, D5). Two separate things are computed.
   - **(a) Matched-condition modes `M`** and the gene-level fallback. For each
     `(gene, condition)` pair of a finding: disease-level GenCC rows with the same gene
     and `mondo` equal to the condition's MONDO id give its modes. Else the **fallback**
     (D4): if all of the gene's GenCC rows (Moderate or stronger) agree on one `moi`, that
     mode, `source = "gencc_gene"`; else no mode. **ACMG genes (D4):** for a gene on the
     ACMG list its contribution to `M` is the bundled ACMG `inheritance` **only**
     (`source = "acmg"`), whatever GenCC says at disease level. Disease-level GenCC modes
     for the matched condition are still listed in the finding's `inheritance` output
     (`source = "gencc_condition"`, information only) but do not enter `M`; they stay in
     `G`, so D5 still blocks `carrier` for an ACMG AR gene that has a dominant GenCC row.
     (Reason: GenCC is mixed AD+AR for genes such as BRCA2, MLH1, KCNQ1, and ClinVar
     records in them often list both conditions; letting those modes into `M` would turn
     a heterozygous ACMG-reportable dominant variant into row 9.) A gene with no GenCC row and not on the ACMG list (for
     example `HFE-AS1`) contributes nothing and is listed with `inheritance = []`. The
     finding's `inheritance` is a list of `{condition, gene, modes, source}` with the
     normalised tokens. `M` is the union of these modes over the finding's pairs.
   - **(b) `G`**, used only for the D5 test and the mixing test: the set of **all**
     distinct GenCC `moi` values (Moderate or stronger) of the finding's genes, **union**
     the bundled ACMG `inheritance` of each of those genes that is on the list. Agreement
     plays no part in `G`. So `M ⊆ G` always, and a gene with both AD and AR conditions
     has `G = {AD, AR}` whatever the matched condition says. For multi-gene records `M`
     and `G` are unions across the record's genes.
   - `M` empty with `G` non-empty means the matched condition has no GenCC mode and the
     gene's modes disagree (no fallback applied).
9. **Interpretation** (closed vocabulary, below) and **caveats** (closed vocabulary,
   below). Words are fixed templates in code; nothing is model-generated.
10. **Filters and held-back counts** (see "Gates").
11. **Order and page.**

### Interpretation vocabulary (closed)

Each finding has exactly one `interpretation` token and a fixed `interpretation_text`
(literal constants below). Evaluated in this order; the first row whose predicate holds
wins. Row 10 has no predicate (catch-all), so the table is total.

Terms. `chrom class`: `X` = non-PAR chrX; `Mt` = chrM; `A` = everything else (autosomes,
PAR, chrY). For interpretation, `D` = `homozygous`, `hemizygous`. A `haploid`
call qualifies for the separate X and mitochondrial rules but is outside `D`. `S` =
`heterozygous`, `half_call`. `M`, `G` as in step 8. `partner` as below. `M_dom` is true
iff (`M` non-empty and `M ⊆ {AD, SD}`) or (`M` empty and `G` non-empty and `G ⊆ {AD,
SD}`). `mixed` is true iff `AR ∈ G` and `G ∩ {AD, SD}` is non-empty (this is the single
definition of "recessive and dominant mixed"; it is on `G`, never on `M`, because of D5).
The sex check affects only the zygosity string (step 6: male `1/1`/`1` on `X` becomes
`hemizygous`); no predicate reads it directly.

| # | token | predicate (exact) |
|---|---|---|
| 1 | `risk_allele_low_penetrance` | catalog `low_penetrance = 1` (any chrom class, zygosity, M, G) |
| 2 | `mitochondrial_variant` | chrom class `Mt` |
| 3 | `x_linked_hemizygous` | class `X` and `zygosity = hemizygous` or `haploid` (any M, G) |
| 4 | `x_linked_heterozygous` | class `X`, zygosity class `S`, and `XL ∈ M` |
| 5 | `two_variants_phase_unknown` | zygosity class `S`, `partner` exists, and not `M_dom` |
| 6 | `consistent_with_affected` | zygosity class `D` and (`AR ∈ M`, or (class `X` and `XL ∈ M`)) |
| 7 | `dominant_variant_present` | `M_dom` |
| 8 | `carrier` | `zygosity = heterozygous`, chrom class not `X`, `M` non-empty, and `G ⊆ {AR}` (so `M ⊆ {AR}` and no AD/SD in the gene in GenCC at Moderate or stronger or in ACMG, D5) |
| 9 | `single_variant_recessive_or_dominant_unclear` | zygosity class `S` and `mixed` |
| 10 | `inheritance_not_determined` | otherwise |

What lands in row 10 (enumerated, so the text below is true for all of it): `G` empty
(no GenCC row, no ACMG entry); `G` made only of modes this tool does not turn into a
reading (`XL` off the non-PAR X, `MT` on a nuclear gene, `DG`, `YL`, or combinations such
as `{XL, AR}` with no `AD`/`SD`) when no earlier row applies; `half_call` or `haploid` on a
recessive-only gene; a heterozygous call on `X` with `M ⊆ {AR}` (no `XL`); a class `D`
call (two copies, or the only X copy) whose `M` has no `AR` and which is not `M_dom`,
including a homozygous call in a mixed gene when the matched condition gave no `AR` (for
example `M` empty, `G = {AD, AR}`): this is deliberately not row 6, because the matched
condition is not known to be recessive, and not row 9, whose text speaks of a single
copy. Row 10's text does not claim that no mode is known.

Fixed `interpretation_text` constants (tests assert these strings exactly):

1. "ClinVar records this variant as pathogenic with low penetrance: many people who have
   it never develop the condition. The number of copies and the modes of inheritance are
   listed beside it. This is not a prediction that a condition will develop."
2. "This is a variant in mitochondrial DNA, which is inherited from the mother. How many
   of the mitochondrial copies carry it (heteroplasmy) was not measured."
3. "Only one X chromosome copy is present at this position. For a variant linked to an
   X-linked condition, one copy is usually enough for the condition to show. This is not
   a diagnosis."
4. "A single copy of a variant on the X chromosome, linked to an X-linked condition. In a
   person with two X chromosomes, expression varies and can be absent or mild; a single
   copy in a person with one X chromosome is unexpected and the call should be rechecked.
   This is not a diagnosis."
5. "Two different pathogenic or likely pathogenic variants were found in this gene. They
   could be on the same copy of the gene or on different copies, and short-read data
   cannot tell which. Only if they are on different copies is the person likely to be
   affected by a recessive condition."
6. "Two copies (or the only X copy) of a variant ClinVar links to a recessive or X-linked
   condition. This is consistent with the condition being present. It is not a
   diagnosis."
7. "One copy is enough to be associated with the condition. Whether, when and how
   severely it shows (penetrance) varies from person to person."
8. "A carrier finding: one copy of a variant linked to a recessive condition, in a gene
   with no dominant condition recorded. A single copy usually causes no condition. It
   matters for family planning. Confirm in a clinical laboratory."
9. "This gene is linked to both recessive and dominant conditions, so a single copy may
   have no effect or may be relevant to health; these data cannot tell which. The modes
   of inheritance are listed beside the finding. Discuss with a genetic professional."
10. "The modes of inheritance found for this gene (listed beside the finding, if any) do
    not allow a reading of this call: none are recorded, or they are ones this tool does
    not interpret, or they do not say which one applies to this variant, or the call is
    uncertain. No claim is made about whether one copy
    matters."

- **The word "carrier" (D5).** It appears (case-insensitive) in the `interpretation_text`
  of token 8 only. It is absent from every other interpretation text (5, 9, 10 included),
  from every `caveat_text` and every ACMG `rule_note`. Condition names copied from ClinVar
  are data and may contain it. A test asserts this over all ten constants and the caveat
  and rule-note constants, and that `carrier` is emitted only under row 8's predicate.
- **Same-gene partner** (row 5, the ACMG `two_*` and `xl_not_single_het` rules): another
  finding in the same gene (any gene of the record) that differs from the finding in
  **`(chrom, pos, ref, alt)`** (not merely `variation_id`; duplicate-location records are
  merged by step 4 and are never partners), with `stars >= 1` (regardless of `min_stars`,
  regardless of call quality) and any ALT-carrying zygosity, except that a class `A`
  `haploid` finding is excluded from both sides of the pairing. Its ploidy does not
  support interpreting the pair. Partners are listed in `same_gene_partners`
  (variation ids, the primary id of a merged finding). A partner held back by `min_stars`
  still counts and its id is listed, with caveat `partner_below_min_stars`. Partner
  low-confidence calls count and add `partner_call_low_confidence`.
- **Sensitive gate and partners (amended by D19).** A multi-gene record can put a hidden
  finding (listed under `{SENSITIVE_GENE, OTHER}`) in the partner set of a visible
  finding in `OTHER`. While the gate is closed, hidden findings take **no part** in
  partner detection: no id, no caveat, no change to a visible finding's interpretation or
  ACMG rule result. There is no `partner_not_shown` caveat. With `include_sensitive=True`
  they pair as usual.
- **Which symbols pair (D20).** Two findings are partners only through a shared symbol
  that has a GenCC row or an ACMG entry; a readthrough or locus symbol with neither (for
  example `NPHP3-ACAD11`) does not pair them.
- Multi-gene records: `M` and `G` are unions across the record's genes, so any mixing of
  recessive and dominant across genes yields row 9 (the cautious token).

### Caveats (closed token vocabulary; each token has a fixed sentence in the output)

`low_confidence_call` (from `_low_confidence`; the same rule `discover` uses),
`low_penetrance`, `common_variant` (D11: `max(af_exac, af_tgp, af_esp) >= 0.01`; "either
a known low-penetrance allele or a doubtful classification"), `heteroplasmy`,
`x_het_in_male`, `half_call`, `multi_allelic_gt`, `partner_below_min_stars`,
`partner_call_low_confidence`,
`single_submitter` (stars = 1), `condition_not_specified` (D24: only when no condition
is named at all), `acmg_rule_note` (when
`acmg_rule_met` is false/null, with the rule sentence), `repeat_or_homopolymer_region`
is **not** attempted (the tool cannot detect it; named in the fixed note instead).
Order is fixed (as listed). `low_confidence_call` does not hide a finding: a pathogenic
call with weak support is shown, flagged and worded "confirm before anything else".
`x_het_in_male` is attached when a heterozygous call is on `X` and the sex check is
`male`.

### Gates, counts and filters

Applied to matches with `stars >= 1`, in this precedence; each finding falls in at most
one held-back bucket:
1. Caller selections `gene` and `acmg_only` narrow the set first; they are **not** counted
   as held back.
2. **Sensitive gate (D7, D18).** If `include_sensitive` is false, findings with any gene
   in `SENSITIVE_GENES` are removed, at any star level. They are counted in
   `held_back.sensitive_genes` **only on the unfiltered query** (no `gene`, `acmg_only`
   false); a filtered query gets no count, no count-dependent note or `next`, and the
   fixed filtered-query sentence (see Amendments). `SENSITIVE_GENES` is a named module constant with its rationale in a comment:
   `BRCA1, BRCA2` (precedent: the FDA-authorised opt-in BRCA report, research §7) and
   adult-onset neurodegeneration genes with no effective prevention: `LRRK2, GBA1, PRNP,
   APP, PSEN1, PSEN2, MAPT, GRN, SNCA, SOD1, TARDBP, FUS`. The legacy symbol `GBA` is also
   in the set (a catalog built from older symbol sets still hides it); this is an alias,
   not a new gene. The response never names the genes or conditions hidden; a test
   scans the serialised response for every symbol in the set when the gate is closed and
   hidden findings exist and finds none (the caller's own `gene=` argument echoed in the
   `filters` object is the only permitted mention). The scan holds for a response with
   no hidden finding too, because a *visible* finding's condition name can name a
   sensitive gene (D26). With `show_withheld_condition_names=True` the caller has asked
   for exactly that name, so the scan runs over the response with the two condition-name
   fields masked out (D28); nothing else in it may name a gene in the set.
3. **Stars gate (D1).** Findings with `stars < min_stars` are removed and counted in
   `held_back.below_min_stars`, with the exact call that shows them (see item 4).
4. `held_back` also carries `below_min_stars_call` and `sensitive_genes_call`, present
   only when the corresponding count is above zero. **Construction:** the string is
   `clinical_variants(` + the caller's non-default values of `gene`, `acmg_only`,
   `min_stars`, `include_sensitive`, `show_withheld_condition_names` (in that order, so
   the worked examples below are unchanged; written `name=value`, strings
   single-quoted as the caller gave them, trimmed) + `)`, with exactly one gate argument
   changed: the stars call sets `min_stars=1`; the sensitive call sets
   `include_sensitive=True`. `limit` and `offset` are never included (offset resets).
   The other gate keeps the caller's own value, so when both buckets are non-zero the
   stars call keeps `include_sensitive` as the caller set it and the sensitive call keeps
   the caller's `min_stars`. **D29 inverts which value is written**: the strings carry the
   caller's *non-default* arguments, and the non-default value of `include_sensitive` is
   now `False`, so it is written only by a caller who closed the gate, and the sensitive
   call (which sets `include_sensitive=True`, now the default) drops it. A
   `sensitive_genes_call` therefore exists only on a gate-closed call, and it names the
   default call. Worked examples:
   - caller `clinical_variants()`: `below_min_stars_call = "clinical_variants(min_stars=1)"`,
     and no `sensitive_genes_call` (the gate is open, so nothing is held back by it).
   - caller `clinical_variants(include_sensitive=False)`:
     `below_min_stars_call = "clinical_variants(min_stars=1, include_sensitive=False)"`,
     `sensitive_genes_call = "clinical_variants()"`.
   - caller `clinical_variants(gene='HFE', min_stars=3, include_sensitive=False, limit=5)`:
     `"clinical_variants(gene='HFE', min_stars=1, include_sensitive=False)"` and
     `"clinical_variants(gene='HFE', min_stars=3)"`.
   - caller `clinical_variants(acmg_only=True, include_sensitive=False)`:
     `"clinical_variants(acmg_only=True, min_stars=1, include_sensitive=False)"` and
     `"clinical_variants(acmg_only=True)"`.
   (D18: for a filtered query the sensitive call appears only inside the fixed
   filtered-query sentence, never as `sensitive_genes_call`.)
   The sensitive text says: "N finding(s) in genes that carry a second opt-in were not
   shown. Some of these conditions have no effective prevention or treatment; consider
   whether you want to know before including them. A genetic counsellor can help."
5. `total_matches` is the number of findings after all gates (before paging) and equals
   the sum a caller would page through. **Every response-level count is computed after the
   gates**, on shown findings only: `total_matches`, `returned`, `acmg.reportable_findings`
   (so it cannot reveal a hidden BRCA1/BRCA2 finding). The only counts that include hidden
   findings are the two `held_back` numbers. Counts of 0-star records are not reported
   (they are never offered).

### Ordering (brief 4)

Sort key, ascending, fully deterministic:
1. ACMG reportable first: `acmg_reportable` (any gene with `acmg_rule_met is True`)
   descending.
2. `stars` descending.
3. Zygosity: for ordering only, `homozygous`, `hemizygous`, `haploid` before class `S`
   (`heterozygous`, `half_call`; `half_call` sorts with `heterozygous`).
4. Call quality: findings without `low_confidence_call` before those with.
5. Tie-breakers for stable paging: gene symbol (first gene; a finding with no gene sorts as the empty string, so first),
   `chrom` in
   `chr1..chr22, chrX, chrY, chrM` order, `pos`, `variation_id`.

### Response model

```
ClinicalVariantsOut(Capped):          # LIST_FIELD="findings", COUNT_FIELD="returned"
  clinvar_release: str                 # 'YYYY-MM-DD' from catalog meta, always present
  catalog_built_at: str | None
  gencc_run_date: str | None
  total_matches: int
  returned: int
  offset: int
  filters: {min_stars, gene, acmg_only, include_sensitive,
            show_withheld_condition_names}
  held_back: {below_min_stars: int, sensitive_genes: int,
              below_min_stars_call: str | None, sensitive_genes_call: str | None}
  acmg: {version: "3.3", genes_on_list: 84, reportable_findings: int} | None
  sex_check: {inferred: str|None} | None     # only when it was computed
  statement: str                       # fixed research-grade statement (below)
  cannot_see: list[str]                # fixed list (below), always present
  findings: list[ClinicalFinding]
  notes: list[str]
  next: list[str]
```
`ClinicalFinding`: `id` (`clinvar:<variation_id>`), `chrom`, `pos`, `ref`, `alt`,
`rsid` (catalog, else the genome row's, else null), `genes: list[{symbol, gene_id,
on_acmg_list, acmg_inheritance, acmg_rule, acmg_rule_met (true|false|null), acmg_rule_note}]`,
`conditions: list[{name, mondo, medgen}]`, `significance` ("Pathogenic", "Likely
pathogenic", "Pathogenic/Likely pathogenic"), `low_penetrance`, `other_terms` (for
example `risk_factor`, shown, never deciding), `stars`, `review_status` (words, for
example "criteria provided, multiple submitters, no conflicts"), `review_status_plain`
(one fixed phrase per star level, for example 2 stars: "several labs agree, using
published criteria"), `molecular_consequence`, `zygosity`, `gt`, `call: CallQuality`,
`clinvar: {variation_id, allele_id, url, also_variation_ids: list[int]}` with `url =
https://www.ncbi.nlm.nih.gov/clinvar/variation/<variation_id>/`, `inheritance` (as
above), `interpretation`, `interpretation_text`, `acmg_reportable: bool`,
`same_gene_partners: list[int]` (never hidden-finding ids, see the sensitive-gate bullet), `caveats: list[str]` (tokens), `caveat_text: list[str]`
(sentences, same order), `next: list[str]`.

- Per-finding `next` (ready-to-call strings, a failing check never fails the tool):
  `query_variant(rsid='rsN')` only when the genome row's own rsID equals the rsID shown
  (`query_variant` looks up the genome's rsid column), else
  `query_variant(chrom='chrN', pos=P)`; `search_literature(...)` is **not** suggested
  (no claim-level grounding for it here).
- Response-level `next`: the two held-back calls when counts are above zero;
  the paging call when more pages exist, built by the held-back construction rule (the
  caller's non-default values of `gene`, `acmg_only`, `min_stars`, `include_sensitive`,
  `show_withheld_condition_names` in that order, unchanged) plus `limit=<limit>` when
  non-default, then `offset=<offset + returned>` last, e.g. caller `clinical_variants(gene='HFE',
  limit=5)` with 12 matches gives `"clinical_variants(gene='HFE', limit=5, offset=5)"`; `genome_summary()` when
  `call.low_confidence` findings exist and the coverage track is absent is not added
  (keep `next` short, at most 3 entries).
- `Capped.cap()` sheds trailing findings over the response budget, as for `discover`.
  `statement`, `cannot_see`, `held_back` are never shed (they are not in the list).
  A single finding exceeding the cap hard-errors through `tool_guard`'s existing path.
  `ClinicalFinding` defines **no** `by_id_hint` (the method is zero-argument on the item
  and cannot know the caller's `offset` or gates, and an `offset` under a changed filter
  set does not address the same finding), so `tool_guard`'s `getattr(..., "by_id_hint")`
  falls back to the generic `response_too_large` suggestion. Nothing about this path
  can emit `include_sensitive=True` or a hidden finding.

### Fixed texts (constants in `clinical.py`; tests assert their presence)

- `statement` (always, success path): "ClinVar release {date}. These are
  research-grade sequencing results, matched to ClinVar's pathogenic and
  likely pathogenic variants. They have not been confirmed by a clinical laboratory and
  must be confirmed in one, with a genetic professional, before any medical decision.
  This is not a diagnosis, and not population screening."
- `cannot_see` (always, success path; one list item each, this exact content, D3, D9):
  1. Copy-number and structural variants (deletions or duplications of whole exons or
     genes).
  2. Repeat expansions (for example Huntington's disease).
  3. Sites where the reference genome itself carries the variant: not assessed in this
     version (factor V Leiden is the best-known example).
  4. Regions that short reads call poorly (for example the CFTR poly-T region, the
     homopolymer and pseudogene regions).
  5. Absence of a finding is not a clean bill of health: variants ClinVar has not
     classified, classified as uncertain or conflicting, or that are not yet known are
     not shown.
- ClinVar citation and GenCC attribution appear in `notes` once, not per finding:
  "Source: ClinVar (Landrum et al., Nucleic Acids Res 2025;53:D1313-D1321), release
  {date}. Inheritance: GenCC (CC0), run {date}. ACMG SF v3.3 (Lee et al., Genet Med
  2025;27:101454)."
- Every response (also zero findings) carries `statement`, `cannot_see` and `clinvar_release`.
- Zero findings: `findings = []` and a `notes` entry that distinguishes the cases:
  "no matching P/LP ClinVar variants at >= {min_stars} stars" versus the held-back
  counts (a zero-finding response with `held_back` counts above zero says that there are
  more behind the gates, never "none found").
- Notes also state, once, when `_looks_like_wgs` is false for the genome: "this genome
  does not look like whole-genome sequencing (array or exome-like): a site with no row
  cannot be read as 'not carried'". When it is true, and the genome has no coverage
  track, the cannot-see item 5 stands as written; no "assumed reference" wording is
  added because the tool lists only calls that exist. With a coverage track the tool does
  not use it (a finding requires a stored call).

### Docstring

The tool docstring opens "Use when ...", is <= 1,500 characters after whitespace
normalisation, and every `name(arg=...)` in it names a real tool and parameter
(`tests/test_steering_text.py` enforces both for all registered tools; the new tool must
pass it unmodified). Content: use only when the person asks about disease-causing or
clinically classified variants, carrier status or ACMG secondary findings; returns
ClinVar pathogenic/likely pathogenic variants found in the genome with condition, stars,
zygosity, call quality, inheritance, an `interpretation` token, ACMG status, caveats and
`next` calls; `min_stars` (default 2), `gene`, `acmg_only`, `include_sensitive` (default
**true** since D29; `false` hides BRCA1/2 and the neurodegeneration genes and reports the
hidden count only when unfiltered), `show_withheld_condition_names` (default false; true
unredacts a withheld condition name and nothing else), `limit` (max 25) + `offset`;
research-grade, confirm in a clinical lab, not a diagnosis; do not re-rank; do not turn a
missing finding into reassurance; offer genetic counselling for a serious finding, or one
with no effective prevention (D29: the docstring is the only surface every client gets,
so it carries that wording; the withdrawn "Ask before including sensitive genes" is
gone).
Model-facing text beyond this docstring is S8's.

### Errors and degradation summary

| Situation | Behaviour |
|---|---|
| genome missing | standard `NotFound` error (`connect_ro`) |
| catalog missing | `NotFound` (`error_type` `not_found`) with the build instruction; no empty result |
| catalog unreadable / unknown build | base `GenoscopeError` (`error_type` `error`) with the build instruction |
| `min_stars`/`limit`/`offset` out of range | `GenoscopeError` naming the valid range |
| ACMG JSON invalid | degraded state of Part 2 (flat ACMG fields null, `acmg_reportable` false, top-level `acmg` null) + note; `acmg_only=True` errors |
| GenCC table empty (catalog built but `gencc` has no rows) | findings returned with `inheritance` empty and interpretation `inheritance_not_determined` (or ACMG-derived via `G`); note "no GenCC inheritance data in this catalog" |
| NULL `dp` or `gq` | unknown measurement, insufficient to resolve a conflict |
| sex check not computable | chrX handling unchanged from "as called" |
| response over cap | trailing findings shed, `truncated`/`truncation` set |

### Performance

Join is index-driven on the genome's `(chrom, pos)`. Target: the production WGS genome
(4.87M rows) answers in a few seconds without the live sex scan; measured and reported by
the orchestrator, not asserted in tests. The live `_variant_stats` fallback only runs
when a non-PAR chrX finding exists and the genome has no valid stored stats. Enrichment
queries are batched. The catalog is read-only and never loaded whole into memory.

### Observability

Usage logging comes with `tool_guard`. No genome data is logged by the tool beyond what
`tool_guard` already records for every tool; nothing is sent to any outside service.

## Amendments after review (D18–D25; these override the text above)

- **D18, filtered queries.** With the gate closed, `gene=<sensitive symbol>` keeps the
  D14 note. Any other filtered query (`gene=` or `acmg_only=True`) carries this sentence,
  which depends only on the arguments: "Findings in genes that carry a second opt-in are
  neither shown nor counted in a filtered query; {call} shows them." `{call}` is the
  held-back construction with `include_sensitive=True`. Its zero-findings note reads
  "no matching P/LP ClinVar variants at >= {min_stars} stars outside the genes that
  carry a second opt-in". The no-call count leaves out sites in sensitive genes while the
  gate is closed, and hidden findings do not trigger the sex check.
- **D21, recessive condition in an ACMG dominant gene.** When the gene's ACMG entry is
  `AD`/`SD` and the variant's own conditions have disease-level GenCC rows, none `AD`/`SD`,
  those modes join `M` (so a single copy reads as row 9), `acmg_rule_met` is null, and the
  rule note is: "The ClinVar condition for this variant is recessive, while the ACMG
  entry for this gene is for a dominant condition, so ACMG reportability is not
  determined here." The finding is not reportable.
- **D22.** `truncating_only` with no recorded consequence gives `acmg_rule_met` null and
  the note "Molecular consequence not recorded in ClinVar: whether this variant is
  truncating (the only kind ACMG SF reports for this gene) cannot be told."
- **D23.** When a gene's GenCC modes are not all listed already, one entry per gene is
  added with all its modes: `{condition: null, gene, modes, source:
  "gencc_gene_all_modes"}`. Every mode in `G` is listed.
- **Paging under the cap.** A shed page always carries the paging call (offset = first
  shed finding), measured within the budget; the truncation text names the returned
  range: "response capped at {budget} chars: returned matches {a}-{b} of {total};
  continue from offset={b}".
- **Unknown build.** `meta.schema_version` must be `1` and the required columns present;
  a `sqlite3.DatabaseError` while reading the catalog becomes the same "unreadable or
  from an unknown build" error.
- **D26, a condition name that names a sensitive gene.** The gate keys on the record's
  own genes, so a condition name could print a sensitive gene the person never opted in
  to (in release 2026-12-08: "BRCA2-related cancer predisposition" on LINC00373, NALF1
  and TMEM132E at 1 star, and "Cerebral amyloid angiopathy, APP-related" on a legitimate
  2-star SPG11 record, which a default call therefore printed). With
  `include_sensitive=False`, any condition name containing a sensitive gene symbol as a
  whole word (case-insensitive; never inside a longer symbol, so `NOTBRCA2X` and `GBA12`
  do not match while `BRCA2-related` and `Gaucher disease (GBA)` do) is replaced by:
  "condition name withheld: it names a gene that carries a second opt-in;
  show_withheld_condition_names=True shows the name" (D28: the phrase names the narrow
  opt-in, never the wide gate). The finding, its gene, its other conditions and its
  interpretation are unchanged, and the hidden count stays as it was (no finding is held
  back by this rule). The withheld name loses its `mondo` and `medgen` too, because
  `MONDO:0700269` / `MedGen:CN377758` resolve straight back to the name. This applies at
  every point where a condition name reaches the output: `findings[].conditions[].name`
  and `findings[].inheritance[].condition` (notes, `next` and the truncation text are
  built only from fixed texts and the caller's own arguments, and a test scans the whole
  serialised response). With the gate open nothing is withheld. The whole finding is not
  hidden, and no phenotype id or variation id is excluded in the builder: both would
  hide legitimate findings in other genes (SPG11 here, and GPSM2, PMS2 and STK11 for the
  same phenotype id). Two 1-star records that name only the phenotype and no symbol
  (VCV 3779443 on no gene and VCV 3779448 on TMEM132E, both with a
  breast-ovarian-cancer phenotype id) are accepted as 1-star noise: they are below the
  default star level, and no release-specific exclusion list is pinned.
- **D28, the narrow opt-in out of D26.** The redaction is switched off by
  `show_withheld_condition_names=True` as well as by `include_sensitive=True`, so reading
  one withheld name no longer costs the whole sensitive gate. It applies at both of D26's
  output points (`findings[].conditions[].name`, with its `mondo`/`medgen` restored, and
  `findings[].inheritance[].condition`) and nowhere else: the sensitive gate still keys on
  the record's own genes, so with the gate closed a finding in `SENSITIVE_GENES` is
  removed, counted only as D7/D18 say, and never rendered, whatever this parameter is.
  A test masks `conditions[].name` and `inheritance[].condition` out of the serialised
  response and scans the remainder for every symbol in the set, with the parameter true
  and a hidden finding present, and finds none. The parameter is echoed in `filters` and
  in every call string (held-back and paging) like the other non-default arguments, so
  following `next` keeps it. Unredacting replaces a fixed 120-character phrase with real
  condition names, which can be longer, so a test measures a worst-case page (25 findings
  of long, repeatedly withheld names) against `config.max_response_chars()` instead of
  reasoning about it: the response is still a `ClinicalVariantsOut` within the budget,
  shed and marked by `Capped.cap` if it has to be. (That test now closes the gate
  explicitly, because the redaction it measures exists only there.)
- **D29 (owner), `include_sensitive` defaults to `True`.** The second gate is withdrawn.
  An ordinary `clinical_variants()` returns findings in `SENSITIVE_GENES` alongside the
  rest; `held_back.sensitive_genes` is 0 and none of `SENSITIVE_NOTE`,
  `SENSITIVE_GENE_QUERY_NOTE` or `FILTERED_SENSITIVE_NOTE` appears. Everything the gate
  does — the counting (D7/D18), the one fixed note for a direct query to a sensitive gene
  (D14), the partner suppression (D19), the condition-name redaction (D26) and its narrow
  opt-in (D28) — is unchanged and still runs when a caller passes
  `include_sensitive=False`. Consequences:
  - The call strings invert, as Gates item 4 now sets out: `include_sensitive=False` is
    the value worth echoing, and `sensitive_genes_call` exists only on a gate-closed
    call.
  - The fixed texts are **not** reworded; they are still the D25 literals. Note for the
    owner: each of them calls the set "genes that carry a second opt-in", which is now
    true only of the caller who closed the gate, not of the product.
  - The response grows, because the ordinary page can now carry sensitive findings. A
    test measures the worst case with the gate open (26 findings in sensitive genes,
    eight long condition names each) against `config.max_response_chars()`.
  - `prompts.clinical_check`'s single ask carries what both asks used to: what a finding
    can and cannot mean, that a finding may name a condition that cannot be prevented or
    treated (naming BRCA1/2 and the adult-onset neurodegeneration genes), and the
    genetic-counsellor pointer. D8's ordering (the ask before the first
    `clinical_variants` call) stands. `prompts.ASK_BEFORE_SENSITIVE` is removed: it
    existed for the withdrawn ask and described nothing else.
  - A client that never loads the prompts never puts that question to anybody. The tool
    docstring therefore carries "offer genetic counselling for a serious finding, or one
    with no effective prevention"; `INSTRUCTIONS` could not take the sentence as well
    without breaking its pinned 3,000-character ceiling, which is recorded here rather
    than paid for by raising the ceiling.
- **D27, call quality and the error path.** `CallQuality` is built only for findings that
  survive the sensitive gate, and a `dp`/`gq` value that is not an integer is read as
  unknown. A malformed row behind the gate (for example `dp = 12.5` or `'abc'`) therefore
  cannot make the tool raise where the same call without that row answers.
- **D25, caveat sentences** (pinned as literals, in output order):
  - `low_confidence_call`: "The call has weak support (low read depth, low genotype
    quality or a failed filter); confirm it before anything else."
  - `low_penetrance`: "ClinVar marks this variant as low penetrance: many people who have
    it never develop the condition."
  - `common_variant`: "ClinVar's population data put this variant at 1% or more: it is
    either a known low-penetrance allele or a doubtful classification."
  - `heteroplasmy`: "Mitochondrial variants can be present in only some copies; a
    diploid-style genotype may understate or overstate the true level."
  - `x_het_in_male`: "Two different alleles were called on the X chromosome in a genome
    inferred male; outside the pseudoautosomal regions that is implausible, so the call
    should be rechecked."
  - `half_call`: "One copy of the variant was seen and the other allele was not called,
    so the number of copies is uncertain."
  - `multi_allelic_gt`: "The genotype at this site also carries another alternative
    allele; one copy of this variant is reported."
  - `partner_below_min_stars`: "Another variant in this gene has fewer stars than
    min_stars, so it is not shown as a finding; it still counts for the two-variant
    reading and its ClinVar id is listed."
  - `partner_call_low_confidence`: "The other variant in this gene has a low-confidence
    call; confirm it before reading the two together."
  - `single_submitter`: "A single submitter classified this variant using published
    criteria (1 star); one claim is weaker evidence than several labs agreeing."
  - `condition_not_specified`: "No submitter named a specific condition for this
    classification."
  - `acmg_rule_note`: the rule note(s) of the finding's genes, joined by a space.
- **D25, ACMG rule notes** (shown when `acmg_rule_met` is not true):
  - `any_plp`: "For this gene ACMG SF reports any pathogenic or likely pathogenic
    variant."
  - `any_plp_missense_needs_evidence`: "For this gene ACMG SF reports a missense-only
    variant only with supporting evidence of heart disease, which these data cannot
    show."
  - `truncating_only`: "For this gene ACMG SF reports only truncating variants
    (frameshift, nonsense or canonical splice site); this variant is not one."
  - `two_plp_variants`: "For this recessive gene ACMG SF reports only two pathogenic or
    likely pathogenic variants, or two copies of one; a single copy is not reportable."
  - `xl_any_plp`: "For this X-linked gene ACMG SF reports hemizygous, homozygous and
    heterozygous variants."
  - `xl_not_single_het`: "For this X-linked gene ACMG SF does not report a single
    heterozygous variant."
  - `specific_variant_homozygous`: "For this gene ACMG SF reports only two copies of one
    specific variant (p.C282Y, NM_000410.3:c.845G>A); other variants and a single copy
    are not reportable."

## Tests (`tests/test_clinical_variants.py`)

Hermetic, `unittest`, fixture style of `tests/test_fun_traits.py` /
`tests/test_discover.py`: a tiny synthetic `result.sqlite` (same `variants` schema and
`(chrom,pos)` index, optional `meta`) and a tiny synthetic `data/clinvar.db` written by
calling the builder's own functions on a small synthetic VCF text and GenCC TSV (so the
builder is tested, not bypassed), injected with `GENOME_DB` / `CLINVAR_DB`. Invented
sites and genes where possible; real symbols only where the rule under test depends on
them (HFE, TTN, ABCD1, LMNA, GLA, BRCA2, LRRK2). Each test's docstring says why the
behaviour matters (repo CLAUDE.md rule 8). No skips. Set `GENOSCOPE_USAGE_LOG=off`.

Tool behaviour (at least):
1. 2-star P het in a gene whose GenCC rows are AR only (and not on the ACMG list):
   `interpretation == "carrier"`, `interpretation_text` equals the row-8 constant, stars 2,
   review status in words.
2. Same variant homozygous: `consistent_with_affected`, ordered before the het.
3. Het P in a dominant ACMG gene (`any_plp`): `dominant_variant_present`,
   `acmg_reportable` true, listed before a higher-star non-ACMG finding.
4. Gene with both AD and AR GenCC conditions, het: `single_variant_recessive_or_dominant_unclear`;
   assert `interpretation_text` equals the row-9 constant and "carrier" (any case) appears
   in none of the finding's fixed text fields (`interpretation_text`, `caveat_text`,
   `acmg_rule_note`). Variant whose own condition is AR-only (disease-level match) but the
   gene has an AD condition elsewhere (so `M = {AR}`, `G = {AD, AR}`): same token (D5).
5. HFE C282Y het: `risk_allele_low_penetrance`, `acmg_rule_met == false`, rule note shown;
   hom: `acmg_rule_met == true`; a different HFE P/LP variant hom: `false`. The fixture
   record has CLNSIG `Pathogenic/Pathogenic,_low_penetrance|risk_factor` (proves the
   builder keeps it and `other_terms` shows `risk_factor`).
6. Two different het P/LP in one AR gene: both findings
   `two_variants_phase_unknown`, `same_gene_partners` cross-referenced; for an ACMG
   two-variant gene `acmg_rule_met == true`; a single het in that gene: `false`. Partner
   at 1 star with default `min_stars=2`: the 2-star finding still says two variants and
   carries `partner_below_min_stars`.
7. 1-star finding: absent by default, `held_back.below_min_stars == 1` and the call
   string present; with `min_stars=1` present with caveat `single_submitter`; counted
   once only.
8. Sensitive-gene finding (BRCA2 fixture): **shown by an ordinary call** (D29), with
   `held_back.sensitive_genes == 0` and no sensitive note. With
   `include_sensitive=False` it is hidden, `held_back.sensitive_genes` is counted, and the
   response text contains none of the `SENSITIVE_GENES` symbols (whole-symbol match with
   word boundaries: `APP`, `GBA`, `FUS` occur inside other symbols). A finding that is
   both sensitive and 1-star is counted in the sensitive bucket only. Every test about
   the gate states which side it is on by passing `include_sensitive` explicitly; none
   relies on the default.
9. Indel match (`ref=GTT`, `alt=G`) found; allele mismatch at the same position (same
   ref, different alt; and different ref) gives no finding; rsID equal but position
   differs gives no finding; rsID missing in the genome but position+alleles match gives a
   finding.
10. Low-confidence call (`dp < 10`): finding still returned, `call.low_confidence` true,
    caveat `low_confidence_call`; ordered after an otherwise equal good call.
11. Somatic-only record (`ORIGIN=2`): never in the catalog, never reported; `ORIGIN=3`
    (germline + somatic) kept.
12. chrX: genome inferred male (stored stats fixture) `1/1` non-PAR: zygosity
    `hemizygous`, `x_linked_hemizygous`; female/undetermined: as called; a PAR position in
    a male: as called; sex check not computed when no chrX finding exists (patch
    `_variant_stats` to fail if called).
12b. Sex-check scope: the only non-PAR chrX match is 1-star and held back by default:
    `sex_check` is still emitted; a PAR-only or autosomal-only genome: not computed.
13. chrM record: `chrM` found from the `MT` catalog contig, caveat `heteroplasmy`.
14. Missing catalog: `error_type == "not_found"`, message "the ClinVar catalog is not
    available on this server", suggestion naming the build command; no exception.
    Catalog file present but not a SQLite database, or lacking `meta.clinvar_release`:
    `error_type == "error"` with message "the ClinVar catalog is unreadable or from an
    unknown build". Missing genome: standard `not_found` error from `connect_ro`.
15. ACMG: `acmg_only=True` filters; each rule in the closed set has a case (`any_plp`,
    `any_plp_missense_needs_evidence` missense-only gives `null` and missense plus a
    truncating term gives `true`, `truncating_only` frameshift true, `nonsense` true,
    `stop_gained` true and missense false, `two_plp_variants`, `xl_any_plp` male/female, `xl_not_single_het`
    single het false, `specific_variant_homozygous`).
16. Ordering: ACMG reportable, then stars, then hom before het, then call quality, then
    stable tie-break; paging with `limit`/`offset` yields no overlap or gap; invalid
    params raise.
17. Common-variant caveat at `af >= 0.01` and not at 0.0099.
18. Fixed texts: `statement`, all five `cannot_see` items, the clinvar release and the
    citation note present on success, on zero findings, and with every gate closed.
19. Zero findings with held-back counts above zero never reads as "none".
21. Interpretation totality: a table-driven test over the cross product of chrom class
    (`A`, `X`, `Mt`), zygosity (`heterozygous`, `homozygous`, `hemizygous`, `haploid`, `half_call`),
    `M` and `G` drawn from the subsets of `{AD, AR, SD, XL, MT, DG, YL}` that satisfy
    `M ⊆ G` (plus `G` empty), partner present or not, `low_penetrance` 0/1: exactly one
    token each; its text equals the constant; `carrier` appears iff row 8's predicate
    holds and no earlier row applies; a class `D` call in a mixed gene with `M` empty or
    without `AR` gives row 10, not 9; non-PAR chrX `1/1` in a female with `M = {XL}` gives `consistent_with_affected`;
    het on `X` in male and in undetermined sex gives `x_linked_heterozygous` with the
    sex-neutral text; `M = {MT}` on a nuclear gene gives row 10.
22. ACMG AR gene (for example MUTYH) whose GenCC also has an AD row at Moderate or
    stronger: a heterozygote is `single_variant_recessive_or_dominant_unclear`, never
    `carrier`; an ACMG AR gene with AR-only GenCC and one het is `carrier`.
23. Duplicate-location records (one genome row, catalog records under two
    `variation_id`s with the same `(chrom,pos,ref,alt)`): one merged finding with
    `clinvar.also_variation_ids`, empty `same_gene_partners`, not
    `two_variants_phase_unknown`, `acmg_rule_met == false` for a `two_plp_variants` gene.
24. Genotype edge cases: `1/2` gives a heterozygous finding with `multi_allelic_gt`;
    `./1` gives `zygosity == "half_call"` with `half_call` and never `carrier`; `0/2`
    gives no finding; a `./.` row before a `0/1` row at the same site yields the `0/1`
    finding.
25. Sensitive gate and partners (with `include_sensitive=False`): a hidden finding under
    genes `{BRCA2, OTHER}` and a visible finding in `OTHER`: the visible finding's
    `same_gene_partners` does not contain the hidden id and the visible finding is
    byte-identical to the one in a world without the hidden finding (D19),
    `acmg.reportable_findings` counts only shown findings, and the whole-symbol scan
    finds nothing. With the gate open (the default) the id is listed.
26. Held-back call strings equal the four worked examples exactly. Response-level
    paging `next` equals the exact string of the worked example above (and, with default
    filters and `limit`, `"clinical_variants(offset=N)"` forms with the caller's
    non-default `min_stars`/`include_sensitive` retained), and following it yields no
    overlap or gap.
27. ACMG gene override: a het P/LP in an ACMG AD gene whose matched condition also has a
    disease-level AR GenCC row (and mixed gene-level GenCC) gives
    `dominant_variant_present`, not row 9; the AR GenCC mode still appears in
    `inheritance` but not in `M`.
28. Ordering totality: a `half_call` sorts with heterozygous; a finding with no gene
    (no GENEINFO) sorts deterministically (empty-string symbol) and paging is stable.
20. Tool description: `<= 1,500` normalised chars, opens "Use when", and registered in
    `mcp.list_tools()`; `tests/test_steering_text.py` passes unmodified.

Star mapping (builder): a table-driven test over **every** review-status string in
research §3 (including the `no_classification_for_the_single_variant` row and the
"conflicting" row), plus an unknown string exits 1 and leaves any existing catalog
untouched.

Builder/catalog (hermetic): selection rules 1-5 one case each (contig `NT_`, ALT `.`,
`Conflicting`, `risk_factor`-only, `Pathogenic,_low_penetrance`, suffix terms, `ORIGIN`
2/3/absent); `MT` -> `chrM`; conditions alignment with equal and unequal counts; MONDO and
MedGen extraction; GenCC filtering (Moderate+ kept, Limited dropped, `Unknown` MOI
dropped, unknown MOI title on a kept-strength row exits 1 and on a Limited row does not); header failures (wrong reference, missing INFO id);
idempotent re-run; failed run leaves the old file; exit codes 0/1/2; `meta` holds
release date.

ACMG file: exactly 84 distinct genes; every `rule` and `inheritance` in the closed sets;
`specific_variant_homozygous` is HFE only; corrupt-file loader returns the degraded state
without raising (and without raising at import).

Full suite and `tests/test_upload.py` pass with zero skips (commands in `brief.md`;
baseline 425 tests OK, upload 6/6).

## Real-data run (once, by the implementer, scratch only)

Run `build_clinvar.py` against the current `clinvar.vcf.gz` (about 200 MB) and the GenCC
export, downloads under `/tmp/claude-1000/s/470482332199/scratchpad/dl/clinical-variants/`
(within the 600 MB budget), never inside the repo; delete files over 5 MB afterwards.
Report in the hand-back: ClinVar release, rows kept, counts by `sig_class` and by stars
compared with research §2.4 (about 368.6k rows with low-penetrance terms; stars 0/1/2/3/4
of 29.6k/232.8k/92.9k/13.0k/23 for the strict-primary set), the drop counts per rule
(including `dropped_somatic` versus 1,126 and ALT `.` records), the distinct `MC`
term names (with counts) seen in TTN and LMNA P/LP records (to confirm the truncating
and missense sets above; `nonsense` versus `stop_gained`), GenCC rows kept and the
share of catalog genes with GenCC data, the built file's size, and the HFE C282Y check
(record present, flags as expected). No genome is read.

## Documentation

- `specs/mcp.spec.md`: add a row to the §8 tool table (`clinical_variants`, source
  `result.sqlite` x `data/clinvar.db`, local) and a short subsection in this stream's own
  words; no other section edited.
- `DEPLOY.md`: the catalog build note above.

## Decisions made while writing (not covered by `decisions.md`; objectively better answers)

- `min_stars` accepts 1-4 only, as D1 says; 0 is not exposed.
- `acmg_only` means "gene on the list", not "rule met"; the rule result is a separate
  field so a single MUTYH heterozygote is visible and labelled.
- Low-confidence calls are shown and flagged, never hidden (hiding a pathogenic call
  silently would break "nothing silently dropped").
- Same-gene partners ignore `min_stars` (>= 1 star) so that a held-back second variant
  cannot make a two-variant gene look like a single "carrier" finding.
- A finding is counted in at most one held-back bucket; sensitivity takes precedence over
  stars.
- GenCC keeps only Moderate, Strong, Definitive (D4 "Moderate or stronger") and is stored
  with only the genes present in the catalog.
- Duplicate-location ClinVar records matched by one genome row are merged into one
  finding (primary = most stars, then lowest id), so one allele never partners itself.
- `by_id_hint` is not defined on the finding model; the generic oversize suggestion is used.
- `G` (all GenCC modes union ACMG) and the fallback mode (agreement only) are separate;
  the word "carrier" is confined to token 8's text.
- `GBA` is added as a legacy alias of `GBA1` in the sensitive set; the D7 list is
  otherwise exact.
- The HFE C282Y coordinates in `acmg_sf.json` are to be verified against the real catalog
  before merge (see Part 2).

## Open questions

None require an owner decision (D13). Two items to watch at review, neither blocks
implementation:

- OPEN QUESTION: Should the response also tell the person about 0-star P/LP matches?
  Option A (chosen): never mention them (D1: "0-star records are never reported"; less
  noise, but a person cannot learn that a very weak record exists). Option B: include a
  count only ("N 0-star records exist, not shown"), more transparent but invites
  anxiety about records ClinVar itself does not support and has no call to show them.
  Spec follows A until the owner says otherwise.
- OPEN QUESTION: Should `acmg_only=True` keep findings whose ACMG reporting rule is not
  met? Option A (chosen): keep them, labelled `acmg_rule_met=false`, so a single
  heterozygote in an ACMG recessive gene is visible. Option B: only rule-met findings,
  matching how a clinical lab would report a secondary finding, but hiding information
  the person asked about.
