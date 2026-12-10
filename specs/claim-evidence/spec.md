# Spec: claim-level evidence, actionability, sensitivity, `highlights` and `actionable` lenses

Status: **draft.** Stream S7 of `specs/plans/insight-surface-v2.plan.md`. Binding inputs:
`specs/claim-evidence/decisions.md` (D1 to D17, cited below), `brief.md`, measured numbers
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
(config.py:309) and `"gwas": "GWAS_DB"` to `_ENV` (config.py:312) so
`config.connect_ro("gwas")` works and raises `NotFound` when the file is absent. `data/gwas.db` is a deploy artifact (volume, like the other catalogs); nothing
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
   non-UKB for a pair when none of **that PMID's supporting rows for that pair** has a
   study with `UKB` or `UKBB` among the `|`-separated tokens of its `COHORT` (studies
   joined by `STUDY ACCESSION`; a study missing from the studies file counts as non-UKB
   and is counted in the build report). This is the **per-pair** reading, chosen
   deliberately: D1 says "at least one of them does not list UK Biobank as a cohort", and
   a publication supports a pair through the rows reported for that pair. It is the
   reading consistent with research's `ukb_only` definition ("every supporting PMID has a
   UKB/UKBB study"), but R§3 words the measured rule as "≥1 PMID whose studies list no UK
   Biobank", which can also mean all studies of that PMID anywhere in the catalog, and the
   measuring script was deleted, so **which reading produced 38,794 cannot be
   confirmed**. The all-studies reading is stricter (a PMID with one UKB study elsewhere
   would be UKB for every pair), so the per-pair build can store more pairs than 38,794.
   The expected count is therefore approximate; the build warns beyond 5 percent
   (build report below), and the real build's counts and the reading used are recorded in
   the PR (section 12). Pairs failing R2 are not stored (D11).
6. **Trait label.** From the efo-map by `EFO URI`; when the URI is absent from that file,
   `MAPPED_TRAIT` if the row has a single URI, else the bare id (R§2). A pair keeps the
   label from its best row.
7. **Best p.** `best_mlog` = max `PVALUE_MLOG` over supporting rows; `best_p` = the
   `P-VALUE` text of that row (e.g. `7E-45`, `1E-5698`).
8. **Alias.** Where `SNP_ID_CURRENT` is numeric and `rs<SNP_ID_CURRENT>` differs from
   the row's rsID (10,694 rows in R§2), record `alias -> rsid` so either id finds the
   pair. When an alias would map to two different stored rsIDs, the alias is dropped and
   counted (a direct rsID match always wins at lookup time).
9. **Release date (source of truth).** The date shown to users and written into every
   `GwasStatement.basis` is the catalog **release date**, never a file timestamp when a
   better source exists. In order: (a) `--release YYYY-MM-DD` when given (always wins; the
   only source for local `--assoc` inputs that are not from `--download`); (b) under
   `--download`, the dated release directory that `releases/latest/` resolves to: the
   script resolves `latest/` once to `releases/YYYY/MM/DD/` (from the final URL after
   redirect, else from the directory listing; the mechanism is unverified, research shows
   only that `latest/` was the 2026-12-08 release), **downloads all three files from that
   one dated directory** (so a release published between the downloads cannot mix
   versions), and takes the date from the directory path; (c) last resort, the date of the
   zip member (`ZipInfo.date_time`; it is the member's modification time, which research
   observed equal to the release date but which is not guaranteed to be), accepted **only**
   when (a) and (b) are unavailable, and then the build prints a warning line and stores
   `release_source = zip_member`; (d) otherwise the build fails (a TSV given without
   `--release`, and not downloaded, is an error). Stored in `gwas_meta` with
   `release_source` (`flag` | `release_dir` | `zip_member`); the build report prints both.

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
--       release_source ('flag'|'release_dir'|'zip_member'), source_url, citation (Cerezo et al., Nucleic Acids Res 53(D1):D998-D1005,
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

No ClinVar or CPIC cross-reference is applied to SNPedia items. The tool docstring (one
sentence, section 8) and the `Insight.actionability` field comment say `none` means no
source-backed action.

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
   rule 4). What this protects: a curated panel item whose **own title** contains a
   rule-4 keyword stays `light` (the panel is hand-curated and its classification is
   trusted over the keyword guess). It does not concern GWAS traits: panel items are
   never given GWAS statements (section 9), so no GWAS trait can reach a panel item.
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

Known misclassifications (not fixed here; the docstring says only that `sensitivity` "can
misclassify", the full list is in the `Insight.sensitivity` field comment and
`specs/mcp.spec.md` section 8; section 8 below gives the docstring budget): keyword
false positives (a protective "cancer" finding is `serious`), false negatives (no keyword
or gene), and a SNPedia insight whose attached GWAS statement names a keyword trait is
`serious` even though the SNPedia sentence does not (conservative; the item is merely
held back from `highlights`).

**GWAS trait counts toward `serious` (D15).** The keyword rule (rule 4) covers the trait
of every GWAS statement attached to the insight, exactly as it covers the title and the
SNPedia summary. Only SNPedia genotype insights carry GWAS statements (section 9), so the
trait reaches rule 4 only for them: a SNPedia pigmentation variant whose GWAS trait names
a carcinoma is `serious`, held back from `highlights` and reported in the held-back count
`k` (section 6 step 4). Because the trait text exists only once `data/gwas.db` is built,
an insight's `sensitivity` can differ between a build without the mirror and a build with
it (a SNPedia insight may move from `health` to `serious`). The `discover` docstring
(one clause) and `specs/mcp.spec.md` section 8 state this (section 13).

**Same rsID as a panel insight and as a SNPedia insight.** A panel (`fun`) insight can
share its `id` with a SNPedia genotype insight (the single-SNP panel traits are keyed by
rsID, e.g. `rs671`; section 4.1). The panel insight is `light` (rule 3) and stays in the
deck; the SNPedia insight for the same rsID can be `serious` through its GWAS trait and is
removed (section 6 step 4). Both are separate insights with separate evidence; nothing is
merged. `k` does **not** count an id that is still shown in the deck by another insight
(section 6 step 4), so the deck never says an item was held back while showing it.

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
   produce an insight** (D17: the bundle gives them no CPIC phenotype and D14 forbids an
   insight whose sentence cannot name one; no genotype-titled sentence is invented for
   them; VKORC1/warfarin is CPIC level A and appears only under
   `pharmacogenomics(gene=...)`; the response note below makes the gap visible);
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
| `why` | `"{phenotype} for {gene}; CPIC has prescribing guidance (level {best}) for {drug list}; raise it with a prescriber or pharmacist before or when one of them is prescribed"` (drug list: up to 5 qualifying drugs alphabetical, then `and N more`). D14 requires the insight's own sentence to carry the prescriber clause, so it is in `why`, not only in `caveats`: a client that shows only `title` and `why` still shows it. |
| `gene` | the symbol |
| `evidence.grade` | best qualifying level: `A` gives `A`; `A/B` or `B` gives `B` |
| `evidence.basis` | `"claim-level: CPIC level {best} for {n} gene-drug pair(s); grades the guideline, not this genotype call"` |
| `caveats` | `"call_confidence:{g.confidence}"`, plus the gene's own `g.caveats` verbatim (de-duplicated) |
| `call`, `rarity`, `direction`, `magnitude` | `null` |
| `actionability` / `sensitivity` | `discuss_with_clinician` / section 4.2 (gene in ACMG list gives `serious`, else `health`) |
| `next` | `["pharmacogenomics(gene=\"{gene}\")"]` |

**Wording (D14).** The prescriber clause is in `why` (table above). The insight also
carries one fixed caveat string, `"this is not a prescribing instruction"`, kept (the
clause is now in `why`, so the caveat no longer repeats it; it states the limit of the
sentence for clients that list caveats).

**Forbidden-token rule, machine-checkable.** In `title` and `why`, none of these stems
may occur, matched case-insensitively with the regex
`\b(?:change|adjust|dos(?:e|age|ing)|switch|avoid|stop|increas|decreas|reduc)\w*` over the
**fixed template text only**: the strings `title`/`why` with the substituted values
`{gene}`, `{phenotype}`, `{best}` and `{drug list}` removed. Phenotype and drug names are
data, not wording: `mcp_server/pgx_panel.json` has the phenotypes `Decreased Function`,
`Increased Function` and `Possible Decreased Function` (SLCO1B1, ABCG2), which contain
the stems and must pass. Because the value is removed before matching, the rule is
independent of whether a phenotype contains `Decreas`. "About a medicine" is not tested
(it is not machine-checkable); the token list is. `caveats` are exempt: the gene's own
`g.caveats` are copied verbatim and the shipped disclaimer says "Never start, stop or
change a medicine on this basis".

Tests: (a) the constant template strings of `title` and `why`, with the four placeholders
replaced by the empty string, match none of the stems; (b) a rendered insight for a gene
with phenotype `Decreased Function` (SLCO1B1 or ABCG2 fixture) passes the same check
after its exact phenotype, gene and drug-list strings are removed, and its `title` still
contains `Decreased Function` (so the removal is not hiding anything, and a whole-text
substring match on `decreas` would have failed it); (c) negative control: a template with
"increase the dose" appended fails the check, so the test can fail; (d) `why` contains
`prescriber or pharmacist` and `before or when one of them is prescribed`; (e) `caveats`
contains `this is not a prescribing instruction`.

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
   number of **distinct ids** among the removed insights **that are not the id of any
   insight in the full interleaved list of step 5** (an rsID that is serious in both
   `surprising` and `good_news` counts once; an rsID whose `serious` SNPedia insight was
   removed but whose `light` panel insight is in the deck counts zero, because that id is
   shown). `k` is therefore computed after step 5.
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
   `good_news` both trigger lookups); the pharmacogene-gap note; the held-back note; the truncation note; the deck
   withheld note; the empty-deck note. There is no page note (none exists in `_discover`).
   - Held-back note, when `k > 0`: `"{k} serious item(s) held back from this deck;
     discover(lens='risks') lists SNPedia risk findings and may not include all of
     them"`; the response `next` is `["discover(lens='risks')"]` (D9); `next` is `[]` when
     `k == 0`. The note makes no per-source claim: `risks` lists only SNPedia items with
     repute Bad, so a held-back `surprising` item with repute Good or none, a held-back
     `fun` item (rule 1 gene match) and a held-back polygenic or pharmacogene item are
     not in it either; the note says only that it "may not include all of them".
   - Pharmacogene-gap note (D17), always, whenever `_discover_pgx` was evaluated in this
     call (`highlights` and `actionable`), including when it raised or produced no
     insight: `"two pharmacogenes with CPIC guidance, VKORC1 (warfarin) and CYP4F2, are
     not covered by discover; use pharmacogenomics(gene=...) for them"`. It names no
     result, phenotype or recommendation. Position: after the GWAS mirror note, before
     the held-back note. In `actionable` it follows the kept degrade notes and precedes
     the shortfall notes of section 7.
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
insights are excluded (section 4.1) and reported through the kept degrade note. Unlike `highlights`, `serious` items are **not** held back (D16: the caller asked for
actionable items by name, and hiding an item meant for a conversation with a clinician
defeats the lens; each carries its `sensitivity`; D9's hold-back is scoped to the default
deck, and the fixed `clinical_variants()` pointer below stays). With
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
**Docstring budget (the 1500 limit stays).** Three existing tests cap the normalised
`discover` description (whitespace collapsed to single spaces) below 1500 characters:
`tests/test_discover.py::test_tool_description_has_use_when_line_and_examples`
(`assertLess(len(d), 1500)`), `tests/test_fun_traits.py::test_description_mentions_fun_and_stays_short`
(same) and `tests/test_steering_text.py::test_tool_descriptions_within_budget`
(`<= 1500`). **None of the three limits is raised.** The old docstring is about 1390
characters, so the docstring is rewritten rather than extended. The text below is the
specified docstring body (1450 normalised characters as drafted; an implementer who
changes a word re-measures with `" ".join(d.split())`):

```
Use when the user asks what is interesting, surprising, good or notable about
their genome and you don't know what to look up. Returns a short, varied deck of
insights (title, why, evidence grade, actionability, sensitivity, `next`
drill-down calls). Examples: discover(); discover(lens='good_news');
discover(lens='polygenic_extremes', min_evidence='C').
`lens`: highlights (default; mixed light deck, serious items held back and
counted), actionable (items with a source-backed action), surprising, good_news,
risks, polygenic_extremes, fun (curated checkable traits such as lactose or
earwax type; each has a self_check question). `min_evidence` (default 'B') keeps
grade A-D at or above it. `population` is inferred when omitted. `limit` (default
8 highlights, else 5; max 25) + `offset` page; local data only.
Rules: `evidence.basis` starts claim-level: (grade is the claim's own),
paper-type proxy: (a PROXY from cited paper types) or score-level:. Read
polygenic extremes against `base_rate`. Items with `low_confidence_call` or
`clump_size`>1 are not independent strong facts. `actionability` none means no
source-backed action, not that nothing can be done. `sensitivity` is a keyword
guess: it can misclassify, and can change once the GWAS mirror is built.
VKORC1 and CYP4F2 give no pharmacogene insight; use pharmacogenomics(gene=...).
Informational, not medical advice. Follow `next`. Rank order is computed by the
server; do not re-rank.
```

Priority if the text must be trimmed (drop from the bottom of this list; items 1, 2, 5
and 6 are required by tests or by D15/D17 and are never dropped): (1) the "Use when" sentence and the three
examples (pinned); (2) the pinned rule strings below; (3) the default `highlights` and
`actionable` lens entries; (4) the three `basis` prefixes; (5) the `none` sentence and
the "can change once the GWAS mirror is built" clause (D15); (6) the VKORC1/CYP4F2 line
(D17); (7) the rest of the `sensitivity` sentence; (8) `limit` defaults wording.

**Content moved out of the docstring** (it cannot fit, and raising the cap would weaken
the tests): the three misclassification caveats (keyword false positives, false
negatives, and a GWAS-trait keyword making a SNPedia insight `serious`, section 4.2) go
to the `Insight.sensitivity` field comment in `schemas.py` and to `specs/mcp.spec.md`
section 8; the fuller VKORC1/CYP4F2 explanation (no CPIC phenotype in the bundle,
VKORC1/warfarin is CPIC level A) goes to the `PgxGene`-facing comment on
`_discover_pgx` and to `specs/mcp.spec.md` section 8; the GWAS statement fields
(trait, publications, best p, grade B, release) go to the `Evidence.associations` and
`GwasStatement` field comments and to `specs/mcp.spec.md` section 8; the `sensitivity`
values and `actionability` values are enumerated in the field comments.

**Pinned rule strings, one decision each** (`test_discover.py` pins six, `test_fun_traits.py`
two):

| String | Decision | Reason |
|---|---|---|
| `PROXY` | kept | still true for SNPedia and genoset insights; the sentence now scopes it to the `paper-type proxy:` prefix |
| `base_rate` | kept | polygenic extremes are still read against it (the PRS base rate is unchanged) |
| `low_confidence_call` | kept | the caveat token and `call` quality are unchanged |
| `clump_size` | kept | SNPedia insights still carry it; non-independence is unchanged |
| `not medical advice` | kept | the `highlights` and `actionable` decks add medicine-related items, so the disclaimer matters more |
| `do not re-rank` | kept | the deck order is computed by the server (round-robin); re-ranking would break the fixed source mix |
| `fun (curated checkable traits` | kept | the `fun` lens entry is unchanged; `test_fun_traits.py` still pins it |
| `except lens 'fun'` | **replaced** | the sentence "a PROXY ... not a claim-level grade, except lens 'fun'" is false after this change (CPIC, GWAS statements and ClinVar are claim-level too, and `fun` is no longer the only exception). `test_description_mentions_fun_and_stays_short` pins instead `claim-level:`, `paper-type proxy:` and `score-level:` (each must appear) in addition to `fun (curated checkable traits`; the `< 1500` assertion is unchanged. This is a substitution of a false pin by a true pin of the same rule, not a loosening. |

The `test_discover.py` assertions are otherwise unchanged (the "Use when" sentence, the
three examples, `< 1500`, the six rule strings, `outputSchema` not None).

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
  `gwas.db` unchanged; `--release` missing for a TSV fails; release source order: `--release` wins over
  everything, a resolved dated directory beats the zip-member date, the zip-member date
  is used only as a last resort with a warning and `release_source = zip_member`;
  per-pair R2 reading: a PMID that has a UKB study only on a different pair, or on a row
  of this pair, is tested both ways (the fixture separates the per-pair reading from the
  all-studies reading, so the test fails if the reading changes).
- A final manual check, run once and recorded in the PR: the real build's pair and rsID
  counts compared with R§3 (about 38,794 and 25,946; the per-pair R2 reading of step 5 can
  legitimately give somewhat more, so the PR records the actual counts and states which
  reading was used, rather than asserting equality).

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
  notes present, one deck withheld note; `k` counts an rsID serious in two sources once, and counts zero for an rsID whose `serious` SNPedia insight was removed while a `light` panel insight with the same id is in the deck (test: fixture with `rs671` as a panel insight and as a SNPedia insight whose GWAS trait contains `carcinoma`: the SNPedia one is absent, the panel one is present, `k == 0`, no held-back note);
  the held-back note has exactly the text of step 8 and makes no per-source claim (it
  does not say which sources' items `risks` contains); a held-back `surprising` item with
  repute Good and a held-back `fun` item are counted in `k` although `discover(lens='risks')`
  does not list them (test asserts the note still reads correctly in that fixture); response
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
- Pharmacogene-gap note (D17): present exactly once in `highlights` and `actionable`
  (also when the pgx source raised or is empty), absent in other lenses, names no
  phenotype or recommendation, positioned as in section 6 step 8. A GWAS trait keyword
  makes a SNPedia insight `serious` (held back, counted in `k`; D15); the same insight is
  `health` with no mirror and `serious` with one.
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
  carry call confidence; the D14 wording tests (a) to (e) of section 5; `next` string resolves via `mcp.call_tool`.
- Sensitivity: composite gene strings (`LCT (MCM6 enhancer)`, `HERC2/OCA2`) tokenised;
  plural (`cancers`) and possessive (`Alzheimer's`) keywords match; each rule and rule
  order (ACMG gene; `rs429358`; a panel item whose own title contains a keyword stays
  `light`, and the identical title on a SNPedia insight is `serious`, which fails if
  rule 3 is moved after rule 4; keyword in title; `ALS` case sensitivity; degraded SNPedia basis (grade null) carries the prefix; PRS for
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
(~917-930) is unchanged in what it asserts (the "Use when" line, the examples, `< 1500`, the six rule strings); the new docstring of section 8 satisfies it as written. `tests/test_fun_traits.py::test_other_lenses_do_not_see_the_panel`: its stated
reason (fun-traits D3) is superseded; `highlights` and `actionable` are both added as
lenses that do load the panel (section 7: `actionable` reads the three lifestyle entries),
and the four old lenses (`surprising`, `good_news`, `risks`, `polygenic_extremes`) remain
asserted as not loading it. `test_description_mentions_fun_and_stays_short`
replaces its `except lens 'fun'` pin as section 8 specifies and keeps `< 1500`;
`test_tool_descriptions_within_budget` is unchanged. `tests/test_summary_hooks.py` per section 11, including the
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
- `DEPLOY.md`: add a "GWAS Catalog mirror (`discover`)" paragraph after the ClinVar
  catalog paragraph (DEPLOY.md:99), in the same style: build locally with
  `python build_gwas.py --download` (writes `data/gwas.db`, about 9 MB; the three source
  files are downloaded to a temporary directory and the 756 MB associations member is
  streamed, not extracted), `gzip -k`, `put data/gwas.db.gz /data/data/`, `gunzip -f` on
  the box; refresh by rebuilding and re-seeding (the catalog releases about every two
  weeks; no automatic updates); the file is public data with nothing about any person;
  absence only degrades `discover` with the section 1.3 note. **No `GWAS_DB` setting is
  needed** in `fly.toml`, `Dockerfile` or `entrypoint.sh`: none of them sets
  `CLINVAR_DB`, `SNPEDIA_DB` or the other catalog variables either; the default
  `data/gwas.db` resolves through the `/app/data -> /data/data` symlink (Dockerfile:45-48)
  and `entrypoint.sh` already re-chowns `/data/data` (entrypoint.sh:14). `GWAS_DB` is an
  override for tests and local runs only.
- `specs/mcp.spec.md` §8: also carries the full misclassification caveats, the
  VKORC1/CYP4F2 explanation and the D15 "sensitivity can change when the mirror is built"
  statement that do not fit the docstring (section 8 above). This is the destination of
  those statements, in addition to the field comments in `schemas.py`.

## 14. Observability and performance

- `discover` logs nothing new per call except `_log.exception` on an unreadable mirror.
  `usage.record` is generic over `LIST_FIELD` and needs no change.
- Added work per call: one `gwas.db` indexed lookup batch, one `_pharmacogenomics(None)`
  evaluation (highlights and actionable only), and the in-memory rules. The polygenic
  precompute is read once. No scan of any catalog.
- A test measures that `discover()` (default) issues no more than one `prs` precompute
  read.

## Open questions

None remaining. Settled by decisions D15 (GWAS trait text counts toward `serious`, with
the consequence stated in section 4.2), D16 (`actionable` shows `serious` items) and D17
(VKORC1 and CYP4F2 yield no insight; the docstring and a response note say so).
