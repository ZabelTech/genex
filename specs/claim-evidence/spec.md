# Spec: claim-level evidence, actionability, sensitivity, `highlights` and `actionable` lenses

Status: **draft.** Stream S7 of `specs/plans/insight-surface-v2.plan.md`. Binding inputs:
`specs/claim-evidence/decisions.md` (D1 to D14, cited below), `brief.md`, measured numbers
in `research.md` (cited as "R§n"). Touches `mcp_server/tools.py`, `mcp_server/schemas.py`,
`mcp_server/config.py`, `mcp_server/clinical.py` (one added field pair), a new
`build_gwas.py`, tests, `specs/mcp.spec.md`, and one added line in
`specs/implemented/fun-traits.spec.md`. Builds on [[insight-discover]], [[fun-traits]],
[[evidence-tier]], [[prs-scoring]], [[response-size-limit]], and the S2 `clinical_variants`
and S3 `pharmacogenomics` tools already on `integration`.

## Goal

Make the grade of an insight rest on the claim itself wherever a source grades the claim
(CPIC level, ClinVar review stars, replicated GWAS association, curated panel), say plainly
on every insight which kind of grade it is, say whether anything can be done about it and
how heavy it is, and make the default `discover()` call return a short, varied, light deck
(`highlights`) instead of one lens. Pharmacogenomics becomes a `discover` source. A new
`actionable` lens lists only items with a source-backed action.

## Non-goals

- Server `INSTRUCTIONS`, `mcp_server/prompts.py`, `skills/` (stream S8). Tool docstrings of
  the tools changed here are in scope. S8 must be told these texts go stale: prompts.py
  ("Call discover() for genotypes that are rare in their ancestry", ancestry story using
  `discover(population=...)`), tools.py `discover` docstring "surprising (default ...)",
  app.py:18-19.
- Any ClinVar-derived content inside `discover` (D3). `discover` never opens `clinvar.db`,
  has no `include_clinical` parameter, and no grade, `sensitivity`, count or `next` entry
  depends on ClinVar data.
- Matching SNPedia free text to GWAS traits; regrading a SNPedia claim from GWAS data (D2).
- GWAS statements as their own insights; single-study GWAS statements (D11); grade A from
  GWAS; checking allele direction or strand against GWAS data; saying "your risk allele".
- New lenses beyond `highlights` and `actionable`; cross-source scores.
- Changing any `clinical_variants` gate, ordering or wording (D4).
- Changing a medicine recommendation anywhere (D14).

## 1. GWAS Catalog mirror: `build_gwas.py` and `data/gwas.db`

### 1.1 Config

`config.gwas_db_path()` returns `$GWAS_DB`, else `data/gwas.db`, in the style of
`clinvar_db_path()` (config.py:78). Add `"gwas": gwas_db_path` to `_RESOLVE`
(config.py:309) so `config.connect_ro("gwas")` works and raises `NotFound` when the file
is absent. `data/gwas.db` is a deploy artifact (volume, like the other catalogs); nothing
builds it at server start.

### 1.2 Build script

`python build_gwas.py --assoc PATH --studies PATH --efo-map PATH [--release YYYY-MM-DD]
[--out PATH]`, with `--download` and `--workdir` following `build_clinvar.py`'s
conventions (argparse, `main(argv) -> int`, `os.replace` of a temp file in the output
directory). Stdlib only (`zipfile`, `csv`, `sqlite3`). Inputs, all from
`https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/` (R§2; never the HTML pages or
the removed `/gwas/api/search/downloads` endpoints):

| Flag | File |
|---|---|
| `--assoc` | `gwas-catalog-associations_ontology-annotated-full.zip` (v1.0.2) or the TSV inside it |
| `--studies` | `gwas-catalog-studies-download-alternative-v1.0.2.1.tsv` (has `COHORT`) |
| `--efo-map` | `gwas-efo-trait-mappings.tsv` |

Behaviour:

1. **Streaming.** The associations zip member (about 756 MB) is read through
   `zipfile.ZipFile.open` and `csv.reader(..., delimiter="\t", quoting=csv.QUOTE_NONE)`;
   it is never extracted to disk.
2. **Header check, fail loud.** Every required column (`PUBMEDID`, `SNPS`,
   `SNP_ID_CURRENT`, `PVALUE_MLOG`, `P-VALUE`, `MAPPED_TRAIT`, `MAPPED_TRAIT_URI`,
   `STUDY ACCESSION`; studies: `STUDY ACCESSION`, `COHORT`; efo-map: `EFO term`,
   `EFO URI`) is looked up by name; a missing column aborts with a message naming it and
   the file. A data row with the wrong field count aborts with its line number. No
   partial database is left behind (temp file removed, existing `gwas.db` untouched).
3. **Row filter.** Keep a row only when `SNPS` is exactly one rsID (`^rs\d+$`; chr:pos,
   ` x `, `; `, `, ` forms are dropped) and `float(PVALUE_MLOG) > 7.30103` (strictly
   greater). That is the one predicate, and it yields strict `p < 5e-8` (D1): the 9,085
   single-rsID rows whose `P-VALUE` is exactly `5E-8` carry `PVALUE_MLOG` 7.30103 and so
   fail it (R§2). A `>= 7.30103` test would admit them and give 61,266 R1 pairs instead
   of 60,644 (R§3). The 38,794 R2 expectation of step 5 and the build report was
   measured with the strict `P-VALUE < 5e-8` test, so it matches `> 7.30103` and does not
   match `>= 7.30103`. Use `PVALUE_MLOG`, never `float(P-VALUE)` (R§2: `1E-5698`
   underflows). A row with an empty or non-numeric `PVALUE_MLOG` is skipped and counted.
4. **Pairs.** A row with k `MAPPED_TRAIT_URI` values (comma separated) counts for each of
   the k terms. The key is `(rsid, efo_id)` with `efo_id` the bare id after the last `/`
   of the URI (e.g. `MONDO_0005148`). A row with no URI is skipped and counted.
5. **Rule R2 (D1).** A pair is stored only when it has at least two distinct `PUBMEDID`
   values passing step 3 **and** at least one of those PMIDs is "non-UKB": a PMID is
   non-UKB for a pair when none of the supporting rows' studies for that pair has `UKB`
   or `UKBB` among the `|`-separated tokens of its `COHORT` (studies joined by
   `STUDY ACCESSION`; a study missing from the studies file counts as non-UKB and is
   counted in the build report). Pairs failing R2 are not stored (D11).
6. **Trait label.** From the efo-map by `EFO URI`; when the URI is absent from that file,
   `MAPPED_TRAIT` if the row has a single URI, else the bare id (R§2). A pair keeps the
   label from its best row.
7. **Best p.** `best_mlog` = max `PVALUE_MLOG` over supporting rows; `best_p` = the
   `P-VALUE` text of that row (e.g. `7E-45`, `1E-5698`).
8. **Alias.** Where `SNP_ID_CURRENT` is numeric and `rs<SNP_ID_CURRENT>` differs from
   the row's rsID (10,694 rows in R§2), record `alias -> rsid` so either id finds the
   pair. When an alias would map to two different stored rsIDs, the alias is dropped and
   counted (a direct rsID match always wins at lookup time).
9. **Release date.** `--release`, else the date of the zip member (`ZipInfo.date_time`),
   else the build fails (a TSV given without `--release` is an error). Stored in
   `gwas_meta`.

Schema (trimmed from R§4: the statement uses no allele or effect, `ukb_only` is always 0
under R2, and the PMID list is not shown, so none is stored):

```sql
CREATE TABLE gwas_assoc(
  rsid TEXT NOT NULL, efo_id TEXT NOT NULL, trait TEXT NOT NULL,
  n_pmids INTEGER NOT NULL,          -- distinct PMIDs at p < 5e-8, >= 2
  best_mlog REAL NOT NULL, best_p TEXT NOT NULL,
  PRIMARY KEY (rsid, efo_id)) WITHOUT ROWID;
CREATE TABLE gwas_rsid_alias(alias TEXT PRIMARY KEY, rsid TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE gwas_meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
-- keys: release (YYYY-MM-DD), rule ('R2: >=2 PMIDs at p<5e-8, >=1 without UK Biobank'),
--       source_url, citation (Cerezo et al., Nucleic Acids Res 53(D1):D998-D1005,
--       doi:10.1093/nar/gkae1070), pairs, rsids, built_utc
```

The citation string is copied from `https://www.ebi.ac.uk/gwas/docs/citation` at build
time authoring; the exact title is unverified (R§2) so only authors, journal, volume,
pages and `doi:10.1093/nar/gkae1070` are stored.

**Build report (stdout and `gwas_meta`).** Rows read; rows kept after step 3; pairs
before R2; pairs and distinct rsIDs after R2; aliases stored and dropped; studies missing
from the studies file; rows skipped for bad p or no URI. The script aborts when pairs
after R2 are zero, and prints a warning (does not abort) when pairs after R2 differ from
R§3's 38,794 by more than 5 percent, because the release changes about every two weeks.

### 1.3 Reader

`_gwas_for_rsids(rsids) -> (dict[rsid -> list[GwasStatement]], note | None)` in
`tools.py`: one `connect_ro("gwas")`, indexed `IN (...)` lookups on `gwas_assoc` and on
`gwas_rsid_alias` (chunked like the existing rsID lookups), release read from
`gwas_meta`. Indexed lookups only, no scan. Failure handling (never raises into
`discover`):

- file absent: note `"GWAS Catalog mirror not built (data/gwas.db); SNPedia insights
  carry no GWAS statement"`;
- file unreadable or lacking a table or the `release` key: note
  `"GWAS Catalog mirror unreadable (<exception class>); SNPedia insights carry no GWAS
  statement"`, the error is logged with `_log.exception`.

The note is added once per call, and only when at least one SNPedia genotype rsID was
looked up in this call (so a call with no SNPedia source work, such as `fun`, `actionable`
or a polygenic-only page, carries no GWAS note). In `highlights` the note is added once
even though both `surprising` and `good_news` trigger lookups; section 6 step 8 gives its
position. Lookups are made for the SNPedia genotype
insights that `_sensitivity` or the response needs: for single lenses, the returned page;
for `highlights`, the up-to-25 SNPedia genotype items per source (sensitivity reads the
GWAS trait, section 4.2 rule 4, before the serious filter and the page slice).

## 2. Schema changes (`mcp_server/schemas.py`)

```python
class GwasStatement(BaseModel):
    trait: str                  # label from the mirror
    efo_id: str
    publications: int           # distinct PMIDs at p < 5e-8
    best_p: str                 # e.g. "3E-1315"
    grade: str                  # always "B" (D2)
    basis: str                  # begins "claim-level: GWAS Catalog ..."
    release: str                # YYYY-MM-DD of the catalog release

class Evidence(BaseModel):      # existing fields unchanged
    associations: list[GwasStatement] = []   # separate from `grade`/`basis`; SNPedia insights only
```

`DiscoverOut` gains a top-level `next: list[str] = []` (as `PgxOut`, `AncestryOut` and
`GenomeSummaryOut` have). It is not the `LIST_FIELD`, so capping is unaffected. Its
contents are given in sections 6 and 7; every string in it is a call that resolves through
`mcp.call_tool` (tests assert this by parsing each string).

`Insight` gains two **required** fields (no default, so a constructor that forgets them
fails at test time rather than silently):

```python
    actionability: str   # "none" | "lifestyle" | "discuss_with_clinician"
    sensitivity: str     # "light" | "health" | "serious"
```

The `Insight.kind` comment gains `"pharmacogene"`; `source` gains `"cpic"`. No other new
fields; D5 forbids an evidence-level field. `DiscoverOut.lens` accepts the two new values.
Field comments state: `none` means "no source-backed action", not "nothing can be done".

`GwasStatement.basis` is exactly:
`"claim-level: GWAS Catalog (release {release}) reports this variant associated with
{trait} at p < 5e-8 in {publications} distinct publications (best p {best_p}); this
grades that association, not the SNPedia summary above; the reported allele and
direction are not used"`. "Distinct" is deliberate: counting PMIDs measures distinct
reports, not independent samples (consortium re-analyses share cohorts; R§3).

## 3. `evidence.basis` prefix on every insight (D5)

`basis` starts with exactly one of these strings, per source (tests assert the prefix on
every insight from every lens, and that no other prefix occurs):

| Source | Prefix | Rest of `basis` |
|---|---|---|
| curated panel (`fun`) | `claim-level: ` | the existing curated basis text (`ev["basis"]`), without the old `_FUN_BASIS_PREFIX` |
| pharmacogenomics (new) | `claim-level: ` | `CPIC level {level} for {n} gene-drug pair(s)` (section 5) |
| GWAS statement | `claim-level: ` | section 2 |
| SNPedia genotype, SNPedia genoset | `paper-type proxy: ` | `_snpedia_basis` output unchanged |
| polygenic score | `score-level: ` | `_prs_basis` output unchanged |

The degraded SNPedia path (`_discover_evidence` building `basis` directly, with `grade`
null: "citation tables unavailable ..." and "evidence tiers unavailable ...") also gets
the `paper-type proxy: ` prefix, so the prefix test holds for every insight. The
existing `_FUN_BASIS_PREFIX` ("curated panel entry, claim-level grade (not the paper-type
proxy the other lenses use): ") is **replaced** by `claim-level: ` plus the curated basis
text, because kept verbatim it would repeat "claim-level" and its "the other lenses"
clause is no longer true. The row for the curated panel therefore reads: prefix
`claim-level: `, rest "the existing curated basis text (`ev["basis"]`)"; the fun-traits
tests that pin the old prefix are updated.

Grades themselves are unchanged for existing sources. The `_GRADE_ORDER` ranking and
`min_evidence` filter treat an A of any prefix identically (existing behaviour; the
prefix is how a reader tells them apart).

## 4. `actionability` and `sensitivity`

Computed by two pure functions in `tools.py`, `_actionability(insight_ctx)` and
`_sensitivity(insight_ctx)`, applied where each `Insight` is built, so every lens returns
both fields.

### 4.1 `actionability` (D3, D6; research §7 as amended)

| Insight | Value |
|---|---|
| pharmacogene insight (section 5) | `discuss_with_clinician` |
| curated panel entry with id `lactase_persistence`, `alcohol_flush_aldh2` or `alcohol_flush_adh1b` | `lifestyle` (list in code; no new panel key; `_FUN_TRAIT_KEYS` untouched) |
| any other panel entry, SNPedia genotype or genoset, polygenic score | `none` |

**Which id is matched.** The lifestyle list is matched on the panel entry id (`t['id']`
for a trait, `model['id']` for a model in `traits_panel.json`) at construction time, inside
`_discover_fun`, not on `Insight.id`. The two alcohol-flush entries are single-SNP traits
whose `Insight.id` is the rsID (`rs671`, `rs1229984`; tools.py:~4266), while the lactase
entry's `Insight.id` is the model id `lactase_persistence`. A test asserts the two
alcohol-flush insights are `lifestyle` through their rsID-keyed insights.

**Undetermined panel entries.** `_model_insight` emits an insight even when a model is
undetermined (title `...: not determined`, a `not_determined_*` caveat, ranked last), so
`lactase_persistence` can be undetermined. The rule: an insight carrying a
`not_determined_*` caveat (a structured caveat token, not note text) is **excluded from
both `highlights` and `actionable`**; it is reported only through the existing "model(s)
were not determined" degrade note (class (a), section 6 step 8), kept in a lens-specific
wording (below). Such an
insight is still returned by `lens='fun'`, unchanged.

**Lens-specific undetermined note.** The existing text (tools.py:4215-4217) says the models
"are listed after every result with a determinate outcome", which is true only in
`lens='fun'`. For `lens='fun'` the text is unchanged. For `highlights` and `actionable`
(where the undetermined insights are excluded) the fun source emits instead
`"{n} model(s) were not determined from this genome and are not shown here;
discover(lens='fun') lists them ({parts})"`, with `{n}` and `{parts}` computed exactly as in
the existing note. It is still a degrade note (class (a)) and is kept verbatim by the deck.
In `actionable`, `n` and `{parts}` count only the lifestyle-eligible models (section 7). It never reaches `actionable` as a
`lifestyle` item and never enters the `highlights` deck, and it is not counted in
`total_matches`.

No ClinVar or CPIC cross-reference is applied to SNPedia items. The tool docstring and
the field comment say `none` means no source-backed action.

### 4.2 `sensitivity` (D7, D12)

First matching rule wins:

`_sensitivity` receives, per source: SNPedia genotype, the finding's SNPedia `summary`
text (which exists only on the finding, not on `Insight`, where it is folded into
`title`), title, gene, rsID and attached GWAS traits; genoset, its summary and title;
polygenic score, `trait_reported` and title; curated panel and pharmacogene, title and
gene only (no summary).

1. **`serious`** when the insight's gene (or any gene of a pharmacogene insight) is in
   the ACMG SF list (`mcp_server/acmg_sf.json`, `genes[].gene`) or in this fixed list. A gene field is tokenised by splitting on non-alphanumeric
   characters and each token is compared case-sensitively against the set (so panel
   strings such as `LCT (MCM6 enhancer)` and `HERC2/OCA2` yield tokens `LCT`, `MCM6`,
   `enhancer`, `HERC2`, `OCA2`): BRCA1, BRCA2, PALB2, MLH1, MSH2, MSH6, PMS2, EPCAM, APC, MUTYH, TP53, PTEN, CDH1,
   STK11, LRRK2, GBA, GBA1, SNCA, PSEN1, PSEN2, APP, MAPT, GRN, C9orf72, HTT, SOD1, PRNP,
   KCNQ1, KCNH2, SCN5A, MYH7, MYBPC3, RYR2, PKP2, DSP, TTN, LMNA, FBN1.
2. **`serious`** when the id or the rsID of the insight is `rs429358`.
3. **`light`** when the source is the curated panel (checked after rules 1 and 2, before
   rule 4, so a pigmentation panel item is not made `serious` by a "carcinoma" GWAS
   trait).
4. **`serious`** when a keyword matches the title, the SNPedia finding summary (genotype
   insights only) or any attached GWAS statement `trait` (case-insensitive; matching
   policy below): cancer, carcinoma, tumor, tumour, lymphoma, leukemia,
   leukaemia, melanoma, Alzheimer, dementia, Parkinson, Huntington, amyotrophic,
   frontotemporal, prion, Creutzfeldt, "sudden cardiac", "sudden death", "long QT",
   Brugada, cardiomyopathy, arrhythmogenic, "aortic aneurysm", Marfan, schizophrenia,
   bipolar, suicide, infertility, stillbirth, lethal, fatal; plus `ALS` matched
   case-sensitively as the uppercase word only. Matching policy: each keyword is wrapped
   `\b` ... `\b`; a single-word keyword additionally accepts an optional plural suffix
   (`(?:s|es)?`) and a trailing possessive (`(?:'s|\u2019s)?`), and the stems `Parkinson`,
   `Alzheimer`, `Huntington`, `Creutzfeldt`, `Marfan` also accept `ism`, `'s`, `s'`
   (so `cancers`, `tumors`, `carcinomas`, `lymphomas`, `Parkinsonism` and `Alzheimer's`
   match; `cancerous` does not and is a documented false negative). Multi-word keywords
   match as written with the plural/possessive suffix on the last word. A polygenic score whose title or trait
   matches is `serious`.
5. **`health`** otherwise.

Keyword matching is a compiled regex built once at import. The ACMG list is read once
(lazy, cached; a missing or unparsable file is a startup-visible error in tests and, at
run time, a `GenoscopeError` that fails the call loudly rather than silently defaulting
to non-serious).

Known misclassifications (documented in the tool docstring, not fixed here): keyword
false positives (a protective "cancer" finding is `serious`), false negatives (no keyword
or gene), and a SNPedia insight whose attached GWAS statement names a keyword trait is
`serious` even though the SNPedia sentence does not (conservative; the item is merely
held back from `highlights`).

## 5. Pharmacogenomics as a `discover` source (D14)

`_discover_pgx(min_evidence)` calls `pgx._pharmacogenomics(None)` once per `discover`
call (the existing worker; no new genome work) and builds at most one insight per gene:

**Inclusion.** For a `PgxGene` `g` (diplotype-kind and single-variant genes alike):

1. the phenotype is determined: `g.phenotype` is non-null and `g.phenotype_candidates`
   has at most one entry. `g.ambiguity` is **not** tested: `call_diplotype_gene` sets it
   to a non-null string when several diplotypes fit but all give the same phenotype
   ("They all give X, so the phenotype is reported"), and that phenotype is determined
   and included. The D18 conventional-call case (several candidate phenotypes) and any
   withheld phenotype (`g.phenotype` null) are excluded, as is the single-site fallback
   (`g.fallback` set, `g.phenotype` null, drugs listed): no insight. VKORC1 and CYP4F2
   have an empty `phenotypes` map, so `g.phenotype` is always null and they **never
   produce an insight** (VKORC1/warfarin is CPIC level A; it is simply not surfaced
   here; `pharmacogenomics(gene=...)` is where it appears);
2. the phenotype is non-normal and not indeterminate: it differs from the bundle's normal
   phenotype for that gene (`_normal_phenotype`, pgx.py:978) and is not the string
   `Indeterminate` (several function pairs map to it in `pgx_panel.json`, e.g. CYP2C9
   `n/a`, CYP3A5, NUDT15, TPMT, SLCO1B1, UGT1A1); an `Indeterminate` phenotype yields no
   insight. When `_normal_phenotype(gd)` returns None for a gene whose phenotype is
   determined (it can; pgx.py:978-986), there is no comparator and therefore **no insight**
   (never "differs from None"; a normal result must not become an insight). A test pins
   this. DPYD (activity-score lookup, normal comparator `2.0`: Normal Metabolizer) and
   ABCG2 (`Normal Function`) do have comparators and can produce insights;
3. `g.drugs` contains at least one pair with `level` in {`A`, `A/B`, `B`} whose
   `applies_to_phenotypes` is null or includes the phenotype. For activity-score genes
   (DPYD), `_assign_drugs` (pgx.py:1247) populates `applies_to_scores` instead of
   `applies_to_phenotypes`; `applies_to_scores` is **ignored**, so any listed A, A/B or B
   pair qualifies once the phenotype is determined and non-normal (rule 2). C, C/D, D and
   B/C pairs are ignored and not counted.

**Fields.**

| Field | Value |
|---|---|
| `id` | gene symbol, e.g. `CYP2C19` |
| `kind` / `source` | `pharmacogene` / `cpic` |
| `title` | `"{gene}: {phenotype}"` |
| `why` | `"{phenotype} for {gene}; CPIC has prescribing guidance (level {best}) for {drug list}"` (drug list: up to 5 qualifying drugs alphabetical, then `and N more`) |
| `gene` | the symbol |
| `evidence.grade` | best qualifying level: `A` gives `A`; `A/B` or `B` gives `B` |
| `evidence.basis` | `"claim-level: CPIC level {best} for {n} gene-drug pair(s); grades the guideline, not this genotype call"` |
| `caveats` | `"call_confidence:{g.confidence}"`, plus the gene's own `g.caveats` verbatim (de-duplicated) |
| `call`, `rarity`, `direction`, `magnitude` | `null` |
| `actionability` / `sensitivity` | `discuss_with_clinician` / section 4.2 (gene in ACMG list gives `serious`, else `health`) |
| `next` | `["pharmacogenomics(gene=\"{gene}\")"]` |

**Wording (D14).** The `why` and `title` never contain "change", "adjust", "dose",
"switch", "avoid", "stop" or "increase/decrease" about a medicine. The insight carries one
fixed caveat string: `"raise this with a prescriber or pharmacist before or when one of
these drugs is prescribed; this is not a prescribing instruction"`. A test asserts both.

Ranking within the source: grade (A first), then gene symbol ascending. `min_evidence`
applies to the grade; insights below it are counted in `withheld_below_evidence`.
`total_matches` counts qualifying genes at or above `min_evidence`. Failure: the
`pharmacogenomics` bundle unavailable (or a genome error after the up-front genome check
of section 6 step 0) raises `GenoscopeError` inside the source; `actionable` and
`highlights` surface it as a note; it never produces a partial insight. A missing or
unreadable genome is handled by that up-front check, not by this source.

Import direction: `pgx.py` and `clinical.py` import from `.tools`, so `tools.py` reaches
`pgx._pharmacogenomics` (here) and `pgx.load_bundle` (section 11) only through
**function-local imports**, never at module level.

`pharmacogenomics` is not a user-selectable `lens` value.

## 6. `lens='highlights'` (the default; D8, D9, D13)

`discover(lens: str = "highlights", min_evidence="B", population=None, limit=<lens
default>, offset=0)`. The `limit` parameter's default becomes `None`, resolved to 8 for
`highlights` and 5 for every other lens (D8); an explicit value is clamped to 1..25 as
today. Lens validation lists all seven values in the error: `surprising`, `good_news`,
`risks`, `polygenic_extremes`, `fun`, `highlights`, `actionable`.

Algorithm (`_discover_highlights`):

0. **Genome check.** Before any source runs, `config.connect_ro('genome')` is opened and
   closed once. A `NotFound` or other `GenoscopeError` from it propagates and fails the
   whole call exactly as today (each source opens the genome itself and
   `_discover_population` swallows genome errors, so without this check a missing genome
   would give five "source unavailable" notes and an empty non-error deck). The same
   check runs first in `actionable`.
1. Resolve population once (`_discover_population`, same inference as `surprising`; its
   note is kept once).
2. Build each source list with the existing lens function at the caller's `min_evidence`
   and the resolved population, `limit=25`, `offset=0`, in this fixed order: `fun`,
   `surprising`, `pharmacogenomics` (section 5), `good_news`, `polygenic_extremes`. The
   polygenic source calls `_discover_prs` exactly once and so reads the precompute once;
   no other source touches it. Sources run **sequentially** in that order (CLAUDE.md
   Rule 2); `_discover` already runs inside `asyncio.to_thread` as a blocking worker, so no
   further concurrency is added.
   **Documented bound.** Each source is cut at its top 25 before step 4, so the deck, `k`
   and `total_matches` are computed over at most 25 items per source, not over every
   eligible item. When any source's own `total_matches` exceeds 25, the deck adds one note
   (step 8) saying so; nothing is silently undercounted.
3. A source that raises `GenoscopeError` (including `NotFound` for a catalog) is skipped
   and adds one note `"{source} source unavailable: {message}"`; the deck continues. The
   genome is not a source failure (step 0). `_discover_fun` does not raise when the panel
   is unusable; it returns an empty result with the note "fun panel unavailable: ...; the
   other lenses are unaffected" (tools.py:4160). `_LensResult` gains `unavailable: str |
   None`, set by `_discover_fun` in that case (the message is the panel's fatal text), and
   `highlights` and `actionable` treat `unavailable is not None` exactly like a raising
   source: one `"fun source unavailable: {message}"` note, the lens's own "fun panel
   unavailable" note is dropped, and the empty-deck note is suppressed.
   Undetermined panel insights are removed here (section 4.1).
4. Remove every insight with `sensitivity == "serious"` from every source list. `k` is the
   number of **distinct ids** among the removed insights (an rsID that is serious in both
   `surprising` and `good_news` counts once).
5. Round-robin in rounds: in each round, each source in the fixed order contributes one
   item, namely its next not-yet-taken item. If that item's id is already taken (first
   occurrence wins; same rsID in `surprising` and `good_news`), the source advances to its
   following item **in the same round** until it yields an untaken item or is exhausted.
   Each source keeps its own order; no scores are compared. The round-robin test pins
   this (a stub where source 2's head duplicates source 1's head: source 2 contributes its
   second item in round 1).
6. `total_matches` = length of the full interleaved list; `offset`/`limit` slice that
   list (paging is stable and deterministic). An out-of-range `offset` returns an empty
   page and **no note** (the current code returns an empty slice silently; tools.py:3224,
   4282); `total_matches` still reports the full list length.
7. `withheld_below_evidence` = the sum over sources of their own counts (excluding
   dropped duplicates is not attempted). `base_rate` is the PRS base rate if any PRS
   insight is on the returned page, else `null`.
8. Notes and `next`. **Classification is structural, not substring matching on note
   text.** Each lens function returns notes through two channels on `_LensResult`: `notes`
   (the flat list as today, in today's order, so single-lens output is unchanged) and
   `shortfall_notes: list[str]`, the subset of `notes` that the function appended through
   one helper for shortfall notes (its own "withheld ... pass min_evidence=..." note, "no
   candidates for lens X" note and panel-has-no-valid-entries note). Everything in `notes`
   not in `shortfall_notes` is a degrade note (SNPedia "citation tables unavailable"/
   "evidence tiers unavailable" and their ungraded `min_evidence` wording, panel
   skipped/undetermined/not_wgs/implausible-reference/model undetermined,
   assumed-homozygous-reference, homref_sensitive exclusions). `highlights` **keeps**
   degrade notes verbatim and **drops** shortfall notes, because those are computed
   against that source's `limit=25` list, not the deck's page. Replacing them, the deck adds
   at most four notes of its own (held-back, truncation, withheld, empty-deck). Order: the
   population note; one note per unavailable source (source order); kept degrade notes
   (source order); the GWAS mirror note (section 1.3; once, even though `surprising` and
   `good_news` both trigger lookups); the held-back note; the truncation note; the deck
   withheld note; the empty-deck note. There is no page note (none exists in `_discover`).
   - Held-back note, when `k > 0`: `"{k} serious item(s) held back from this deck;
     discover(lens='risks') lists serious-looking SNPedia risk items, but items held back
     from good_news, polygenic_extremes and pharmacogenomics are not in that lens"`; the
     response `next` is `["discover(lens='risks')"]` (D9); `next` is `[]` when `k == 0`.
     The note does not claim the held-back items are in that lens.
   - Truncation note, when any source's own `total_matches` exceeds 25: `"{names}: more
     than 25 eligible items; the deck covers the top 25 of each source"` (`names` the
     affected sources, source order, comma separated).
   - Deck withheld note, when `W > 0` (`W` is `withheld_below_evidence`): `"{W} more
     candidate(s) graded below {min_evidence} were withheld; pass min_evidence='{lower}' to
     include them"`, with `{lower}` the next lower grade than `min_evidence` (`A` gives
     `'B'`, `B` gives `'C'`, `C` gives `'D'`). When `min_evidence` is already `'D'` nothing
     lies below it, `W` is 0 and no note is emitted.
   - Empty-deck note `"no candidates in any highlights source"`, only when `total_matches
     == 0 and k == 0 and W == 0` and no source was unavailable (raised or `unavailable`
     set), mirroring `_discover_genotype_lenses`. It does not fire for an out-of-range
     `offset`, or when every candidate was held back as serious or withheld below
     `min_evidence`.
9. Source lists are not shortened by the response cap beyond the normal `cap()`;
   everything added by this spec (`associations`, the two new fields, longer `basis`
   prefixes) is inside the measured size, and tests that exercise a full 25-item page
   assert `len(out.model_dump_json()) <= budget`.

Empty case: every source empty or unavailable returns `insights=[]`, `total_matches=0`
and the notes explaining why; it is not an error.

## 7. `lens='actionable'`

Contains only insights with `actionability` in {`discuss_with_clinician`, `lifestyle`}.
Sources: `pharmacogenomics` (all `discuss_with_clinician`) and `fun` (only the three
`lifestyle` panel ids). Order: all `discuss_with_clinician` items, then all `lifestyle`
items; within a band by grade (A first) and then the source's own order. The `fun`
source is read unpaged (all panel entries, not one 25-item page). A source error, including the fun panel's `unavailable` result, becomes
one `"{source} source unavailable: ..."` note, as in `highlights`; undetermined panel
insights are excluded (section 4.1) and reported through the kept degrade note. Unlike `highlights`, `serious` items are **not** held back
(the caller asked for actionable items by name; each carries its `sensitivity`). With
shipped data this is currently hypothetical: no gene in `pgx_panel.json` is on the ACMG
list or the fixed list and no PGx title contains a keyword, so no PGx item is `serious`
today; the rule matters if the bundle or the lists change.
`min_evidence`, `population`, `limit` (default 5), `offset` behave as for other lenses.

**Eligibility-scoped counts.** `total_matches`, `withheld_below_evidence` and the
panel-undetermined notes are computed over items eligible for this lens only: the panel is
filtered to the three lifestyle ids **before** grading and genotype determination (so the
other 18 entries, of 16 traits plus 5 models = 21, are neither counted below `min_evidence` nor reported as undetermined),
and the PGx source counts only its own qualifying genes. A test with a panel where only a
non-lifestyle entry is below `min_evidence` asserts `withheld_below_evidence == 0`.
Only degrade notes (section 6 step 8 class (a), with the lens-specific undetermined wording
of section 4.1) pass through, plus two lens-specific shortfall notes:

- Withheld note, when `withheld_below_evidence > 0` and the page is short (fewer than
  `limit` insights returned): the deck withheld note text of section 6 step 8, with `W` =
  `withheld_below_evidence` (`{lower}` rule and no-note-at-`'D'` unchanged).
- `"no candidates for lens 'actionable'"`, only when `total_matches == 0 and
  withheld_below_evidence == 0` and no source was unavailable (raised or `unavailable`
  set). Never for an out-of-range `offset`, and never when items were withheld below
  `min_evidence`.

So `discover(lens='actionable', min_evidence='A')` with only B-grade items (the B-grade PGx
pairs, `alcohol_flush_adh1b`) returns `insights=[]`, `total_matches == 0`, the withheld
note with `pass min_evidence='B'`, and no "no candidates" note.

Every response of this lens, including an empty one, has the top-level
`next == ["clinical_variants()"]` (D3: one fixed entry, unconditional; `discover` does not
check whether that tool would find anything). Each insight keeps its own `next` as built
(PGx: `pharmacogenomics(gene=...)`). Tests assert that `clinical_variants()` resolves via
`mcp.call_tool`.

## 8. `lens='surprising'` and the other lenses

Unchanged in behaviour, available by name. Each insight gains the two new fields and the
`basis` prefix. SNPedia genotype insights gain `evidence.associations` (section 9).
Docstring of `discover` is rewritten: default `highlights`; grade rule now says
"`basis` starts with `claim-level:`, `paper-type proxy:` or `score-level:`"; mentions
`actionable`, `actionability`, `sensitivity` and the misclassification caveats, and states that VKORC1 and CYP4F2 never
produce a pharmacogenomics insight (empty phenotype map; VKORC1/warfarin is CPIC level A;
see `pharmacogenomics(gene=...)`). The
docstring keeps its "Use when ..." first line and examples (`tests` pin this).

## 9. GWAS statement on SNPedia insights (D2)

For each SNPedia genotype insight with an rsID, after the existing grade is computed,
`_gwas_for_rsids` supplies up to 3 statements, ordered by `publications` desc, `best_mlog`
desc, trait asc, put in `evidence.associations`. `evidence.grade`, `evidence.basis`,
`why`, `title` and ranking are unaffected (they never read the statements; a
test builds an insight with and without the mirror and asserts these fields are equal).
Genosets and panel items get none. No ClinVar, no free-text matching. When the mirror is
absent the field is `[]` and the note of section 1.3 is added.

## 10. `clinical_variants`: claim-level grade (D4)

`ClinicalFinding` (clinical.py:570) gains `grade: str` and `basis: str`, filled in
`_render` (clinical.py:923):

| Condition | `grade` |
|---|---|
| `stars` 3 or 4 | `A` |
| `stars` 2 | `B` |
| `stars` 1 | `C` |
| `low_penetrance` is true | the above, capped at `B` (A becomes B; B and C stay) |

`ClinicalFinding.significance` can only be `Pathogenic`, `Likely pathogenic` or
`Pathogenic/Likely pathogenic`, and `build_clinvar.py` `_KEEP_TERMS` drops risk-allele
classifications, so a "risk allele" test could never fire and is not specified: the cap
fires on `low_penetrance` only.

`basis` is `"claim-level: ClinVar review status '{review_status}' ({stars} star(s))"`,
with `"; capped at B: low penetrance"` appended when the cap applied. No other field, gate, ordering, caveat or wording changes; existing
`clinical_variants` tests must pass unmodified except for ones that compare the complete
serialized finding, which gain the two keys. The tool docstring gets one sentence saying
what `grade` is.

## 11. `genome_summary` hook (D10)

`genome_summary` offers `discover()` (still first in `next`, still capped at three) when
**any** `highlights` source works: SNPedia present, the fun panel loads, polygenic scores
evaluated (> 0), or the pharmacogenomics bundle loads (a cheap `load_bundle()` check
without calling genes; failure means "not working"). The other three entries keep their
current gates and order. `tests/test_summary_hooks.py::test_snpedia_db_absent` changes
accordingly: its expectation gains `discover()` when the panel or bundle loads.

The ancestry hooks that point at rarity (`discover(population=...)` is emitted at exactly one place,
`_infer_ancestry_hooked`, tools.py:2046) becomes `discover(lens='surprising',
population=...)`: they exist to show rarity, which the new default no longer
foregrounds. The `query_findings` browse hook string is unchanged.

## 12. Tests (hermetic; tiny synthetic catalogs)

New: `tests/test_gwas_build.py`, additions to `tests/test_discover.py` (and a new
`tests/test_claim_evidence.py` for the deck and rules), `tests/test_clinical*.py`.

`build_gwas.py` (synthetic 20-row associations TSV in a zip, studies TSV, efo-map):
- pair with 2 PMIDs, one UKB-only and one non-UKB: stored; both UKB-only: not stored;
  single PMID: not stored; `5E-8` exactly: excluded, `4.9E-8` kept; `PVALUE_MLOG` used for `1E-5698`;
  multi-SNP, chr:pos and `x` rows dropped; row with 2 URIs yields 2 pairs; trait
  fallbacks (URI missing from efo-map with one URI, with several); alias both ways;
  bad header, short row, zero pairs each fail loud with no output file and an existing
  `gwas.db` unchanged; `--release` missing for a TSV fails.
- A final manual check, run once and recorded in the PR: the real build's pair and rsID
  counts compared with R§3 (about 38,794 and 25,946).

`discover`:
- Every insight from every lens has a `basis` prefix in the closed set of section 3
  and the two fields in their closed value sets (parametrized over lenses).
- Default call equals `lens='highlights'`; default limit 8, others 5; explicit limit clamp.
- Round-robin order with a stub per source; deduplication; `serious` left out and counted
  in the note; paging slices the interleaved list (page 2 equals items 9 to 16 of a
  `limit=25` call); a raising source becomes a note and the others are shown;
  `_discover_prs` is called exactly once per call (patch counter); a source with more than
  25 eligible items adds the truncation note and `total_matches`/`k` are over the top 25;
  an out-of-range `offset` gives an empty page, no extra note and no empty-deck note.
- `discover` never opens `clinvar.db`: monkeypatch `config.connect_ro` to fail on
  `"clinvar"` and run every lens (D3); no `include_clinical` parameter in the tool
  schema.
- Missing genome (`connect_ro('genome')` raising `NotFound`): `highlights` and
  `actionable` each return the error, not an empty deck with source notes.
- `highlights` notes: per-source withheld and "no candidates" notes are absent, degrade
  notes present, one deck withheld note; `k` counts an rsID serious in two sources once;
  the held-back note does not name the held-back items as being in `risks`; response
  `next == ["discover(lens='risks')"]` iff `k > 0`; empty-deck note fires only when
  `total_matches == 0 and k == 0 and W == 0` and no source unavailable (not when all
  candidates were serious or withheld); classification is by `shortfall_notes`, tested with
  a degrade note whose text resembles a shortfall note; the deck withheld note has the
  exact text of step 8 (`'C'` for `B`, no note at `D`); the GWAS note appears once, after
  the kept degrade notes; fun panel unusable (`_LensResult.unavailable` set) gives one
  `fun source unavailable` note, no empty-deck note, in `highlights` and `actionable`;
  an undetermined `lactase_persistence` model is absent from `highlights` and `actionable`
  and the lens-specific note `"... were not determined from this genome and are not shown
  here; discover(lens='fun') lists them (...)"` is present (not the "listed after every
  result" text), while `lens='fun'` keeps the original text.
- `actionable` with `min_evidence='A'` and only B-grade items (B-grade PGx pairs,
  `alcohol_flush_adh1b`): empty list, withheld note naming `'B'`, no "no candidates" note;
  with nothing at all, the "no candidates" note appears; out-of-range `offset` emits neither.
- `actionable`: response `next == ["clinical_variants()"]` (also when empty);
  eligibility-scoped counts (section 7); only the two actionability values; order; a `serious` PGx item keeps
  its `sensitivity` (uses a patched serious-gene set or a synthetic bundle, since shipped
  data has no such case; section 7); `clinical_variants()` resolves via `mcp.call_tool`.
- PGx: normal phenotype, ambiguous phenotype (several candidates, the D18 conventional
  call), `Indeterminate` phenotype (e.g. CYP2C9 `n/a`), withheld phenotype, SLCO1B1
  single-site fallback (`fallback` set, phenotype null, drugs listed), VKORC1 and CYP4F2
  (never an insight), the agreed-phenotype case (several diplotypes, one phenotype,
  `ambiguity` non-null: produces an insight), DPYD and ABCG2 (comparator exists; a DPYD pair with `applies_to_scores` set qualifies
  regardless of score, because `applies_to_scores` is ignored), a gene whose
  `_normal_phenotype` is None with a determined phenotype (no insight), only C/D
  pairs, and a drug whose `applies_to_phenotypes` excludes the phenotype each
  produce no insight or no pair; A gives grade A, A/B and B give grade B; `caveats`
  carry call confidence; wording test of D14; `next` string resolves via `mcp.call_tool`.
- Sensitivity: composite gene strings (`LCT (MCM6 enhancer)`, `HERC2/OCA2`) tokenised;
  plural (`cancers`) and possessive (`Alzheimer's`) keywords match; each rule and rule
  order (ACMG gene; `rs429358`; panel item with a
  carcinoma GWAS trait stays `light`; keyword in title; `ALS` case sensitivity; degraded SNPedia basis (grade null) carries the prefix; PRS for
  a keyword condition is `serious`; default `health`). Actionability: the three
  lifestyle ids (the two alcohol-flush ones asserted through their rsID-keyed insights,
  `rs671` and `rs1229984`) and a non-listed panel id.
- GWAS statement: present with release, grade `B`, `basis` prefix; SNPedia grade, basis
  and `why` identical with and without the mirror; mirror absent and unreadable (garbage
  file) each give `discover` working with the section 1.3 note; alias lookup.
- Size: a full page with 3 statements per SNPedia insight satisfies
  `len(out.model_dump_json()) <= budget`.
- Outputs carrying `ErrorOut` are annotated `-> X | ErrorOut` and exercised through
  `mcp.call_tool`.

`clinical_variants`: grade table of section 10, cap case on `low_penetrance`, and that the finding's other
fields and order equal the pre-change output for the same fixture.

**Existing tests (R§9).** Tests that call `discover()` without a lens and assert
`surprising` behaviour (R§9 rows at test_discover.py 630-711, 816-821, 844-849, 887-905,
993-1030, 1083-1093) pass `lens='surprising'`, each with a one-line reason: they are about
that lens's ordering, withheld counts or rarity. None is loosened. Exceptions rewritten
for the new default: `test_caller_population_other_than_eur_has_no_rows` (asserts the
`surprising` note under `lens='surprising'`, and that `highlights` fills from fun and
good_news), `test_genome_without_dp_gq` (asserts `call.dp` only for items that have a
`call`, and that PRS and PGx items have `call is None`). `test_validation_errors_list_valid_values`
and the `_DISCOVER_LENSES` tuple gain the two values. The docstring-pinning test
(~917-930) is updated to the new docstring while still requiring the "Use when" line and
examples. `tests/test_fun_traits.py::test_other_lenses_do_not_see_the_panel`: its stated
reason (fun-traits D3) is superseded; `highlights` is added as a lens that does load the
panel, and the others stay asserted. `test_description_mentions_fun_and_stays_short`
follows the new wording. `tests/test_summary_hooks.py` per section 11, including the
ancestry-hook expectations (~925, ~956) and the comment at ~1036. Tests that pin
`basis` text of fun, SNPedia or PRS insights gain the prefix.

## 13. Documentation edits

- `specs/mcp.spec.md` §8 (`discover`): lenses, default, `limit` default, new fields,
  prefixes, GWAS statement, pharmacogenomics source, `actionable`, `highlights`
  algorithm summary, the `clinical_variants` `grade`/`basis`, the `genome_summary` hook
  rule, and the row 5 data-source column (`gwas.db` added; `clinvar.db` explicitly not).
- `specs/implemented/fun-traits.spec.md`: one line under the non-goal that says `fun` is
  never blended and the default stays `surprising`: "Superseded by
  specs/claim-evidence/spec.md: `highlights` (now the default) blends `fun` items."
- Deploy checklist note (for the orchestrator): download the three GWAS files, run
  `build_gwas.py` on the volume, set nothing else; absence only degrades with a note.

## 14. Observability and performance

- `discover` logs nothing new per call except `_log.exception` on an unreadable mirror.
  `usage.record` is generic over `LIST_FIELD` and needs no change.
- Added work per call: one `gwas.db` indexed lookup batch, one `_pharmacogenomics(None)`
  evaluation (highlights and actionable only), and the in-memory rules. The polygenic
  precompute is read once. No scan of any catalog.
- A test measures that `discover()` (default) issues no more than one `prs` precompute
  read.

## Open questions

OPEN QUESTION: **GWAS trait text counts toward `serious`.** Section 4.2 rule 4 lets a
keyword in an attached GWAS statement's trait make a SNPedia insight `serious`. Option A
(chosen as the conservative default): it counts, so a SNPedia pigmentation variant with a
"basal cell carcinoma" GWAS trait is held back from `highlights`; risk is hiding light
items. Option B: only `title` and SNPedia `summary` count; risk is showing, in the default
deck, an insight whose attached statement names a serious condition. D7 says "title,
summary or trait" without saying whose trait.

OPEN QUESTION: **`actionable` shows `serious` items.** Section 7 shows a `serious`
pharmacogenomics item (e.g. a gene on the ACMG list) because the caller asked for
actionable items by name and sees `sensitivity`. Option A (chosen): show. Option B: hold
`serious` items back here too and point to `clinical_variants()`; safer for a browsing
user, but D9 applies the hold-back only to `highlights`.

OPEN QUESTION: **Surfacing genes that can never yield an insight.** Section 5 emits
nothing for VKORC1 and CYP4F2 (empty `phenotypes` map, so `g.phenotype` is always null),
although VKORC1/warfarin is CPIC level A; the `discover` docstring names both. Option A
(chosen): leave them out and say so in the docstring; no guessing of a phenotype from the
single site. Option B: add a variant-level insight for them (for example from
`g.site`/`cpic_wording`); broader coverage, but it bypasses the determined-phenotype rule
and needs its own wording review under D14.
