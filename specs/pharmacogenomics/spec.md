# Spec: `pharmacogenomics(gene=None)` — CPIC star-allele calling from a variants-only genome

**Current guidance (19 December 2026).** [Original feel, O10, O12 and O14](../original-feel/decisions.md)
override the original schema and steering decisions below. Attribute quoted
recommendations to CPIC and keep alternatives conditional on phenotype and population.
Separate observed calls from assumptions and inferred phenotypes. Explain unresolved
matches, panel scope and individual quality limitations. Recommend confirming medication
decisions with a qualified clinician and appropriate testing.

Status: **draft.** Stream S3 of insight surface v2 (`specs/plans/insight-surface-v2.plan.md`).
Additive: one new tool in a new module, one new checked-in data bundle, one development-time
build script. No change to existing tools, models, `INSTRUCTIONS`, prompts or skills.
Supersedes the sketch `specs/backlog/pgx-star-alleles.spec.md`.

Binding inputs: `specs/pharmacogenomics/brief.md`, `decisions.md` (D1 to D24; D17 to D24 were
added after review and amend D12 and D15),
`research.md` (verified CPIC facts, coordinate method, gene table, pitfalls). Where this spec
cites "research §X" the section is authoritative for the fact; this spec decides how it is used.

Files: new `build_pgx_data.py` (repo root), `mcp_server/pgx.py`, `mcp_server/pgx_panel.json`,
`mcp_server/PGX_DATA.md`, `tests/test_pharmacogenomics.py`. Surgical edits: one import line in
`mcp_server/server.py`; a new section in `specs/mcp.spec.md` (its §17.A deferral of guideline
prose is unchanged); move `specs/backlog/pgx-star-alleles.spec.md` to `specs/implemented/` with
a pointer line to this spec. Nothing in `tools.py` or `schemas.py` unless an existing helper must
be made importable (see "Reused helpers"); if so, say so in the hand-back.

## Goal

Tell a healthy person what their genome says about how they are likely to respond to common
medicines: for each of a fixed set of pharmacogenes, the pair of star alleles (the diplotype),
the CPIC phenotype (for example "CYP2C19 Intermediate Metabolizer"), and which drugs that
phenotype matters for, with CPIC's level and a link to the guideline. The answer is a diplotype
inferred from several defining sites, not a single SNP, which is why reading SNPedia one variant
at a time (today's behaviour) gives the wrong picture. The tool is honest about what it measured,
what it assumed (sites with no row on a whole-genome file) and what it cannot tell (unphased
ambiguity, genes needing copy-number or HLA typing).

## Non-goals

- CYP2D6, G6PD, HLA-A, HLA-B, MT-RNR1, CFTR, RYR1, CACNA1S, NAT2, CYP2B6, IFNL3, and any gene
  needing copy-number, structural or HLA typing. They are listed under `not_callable` (D3, D4);
  no SNV-only diplotype is ever emitted for CYP2D6.
- Personal prescribing instructions and drug-interaction logic. CPIC's own recommendation
  and implication text are included when available (O12).
- Reading the raw DeepVariant VCF's RefCall records to confirm reference sites (first follow-up).
- Showing results in `discover` (stream S7 reads this tool's output).
- Instructions, prompts, skill text, other tools' docstrings (stream S8).
- Phasing, combination/partial alleles (PharmCAT's research-use `[*6 + *14]` forms), CPIC
  frequency tables, population frequencies of phenotypes.
- Any outside call at run time. The tool reads the bundle and the genome only.

## Current behaviour (grounded)

- Genome: `result.sqlite` table `variants(chrom, pos, rsid, ref, alt, qual, filter, gt, dp, gq,
  info)`, GRCh37, plus strand, only non-reference PASS calls, multi-allelics split, indels
  left-aligned. Production uses `chr`-prefixed contigs, test fixtures bare ones
  (`_norm_chrom`, tools.py:49). rsIDs may be missing or merged: join by position and alleles.
- Existing machinery reused, not copied: `tool_guard`, `GenoscopeError`, `_gt_alleles`,
  `_low_confidence(dp, gq, filt)`, `_looks_like_wgs(conn)`, `_callable_status(conn, sites)` (the
  optional `callable_regions` table), `_has_table`, `_has_columns`, `config.connect_ro("genome")`. The fun-traits
  `_determine_genotype` (tools.py:3350) is the closest precedent for site resolution
  (callable track, then WGS assumption); this tool needs a multi-allelic and indel-aware variant
  of it keyed to bundle sites, so it gets its own small resolver in `pgx.py` that calls the
  shared primitives above.
- Today SNPedia-based tools see only non-reference genotypes with an SNPedia entry; they cannot
  say "CYP3A5 *3/*3" or "CYP2C19 *1/*1". There is no PGx tool.
- `_ASSUMED_REF_MIN_FREQ` (fun-traits: refuse the "no row means reference" assumption where the
  reference genotype is rare in the person's population) is **not** applied here: it is keyed by
  rsID in `pop_freq`, which the bundle's sites do not all have, and VKORC1 rs9923231 in East
  Asians (reference homozygote about 1 percent) shows the guard would suppress a legitimate
  common result. The assumption is instead always labelled and counted (D5).

## Data bundle: `mcp_server/pgx_panel.json`

One versioned JSON, about 90 KB, checked in, validated at load, never raising at import
(precedent: `mcp_server/traits_panel.json`). Plain JSON, deterministic key order and
formatting (`sort_keys=True`, `indent=None` with a newline). `provenance.date_accessed` is an
input of the build, not the run date: the build takes a `--date-accessed YYYY-MM-DD` flag
defaulting to today, so a rebuild with unchanged inputs and the same flag value is byte-identical.

### Header

| key | content |
|---|---|
| `schema_version` | integer, starts at 1; the loader rejects a higher value with a clear message |
| `panel_version` | string, `cpic-<CPIC version>+pharmcat-<PharmCAT version>`, e.g. `cpic-1.61.0+pharmcat-3.4.0` |
| `provenance` | `cpic_version`, `cpic_data_release_date`, `date_accessed` (ISO date), `pharmcat_version`, `pharmcat_positions_file`, `source_urls`, `genome_build` (`GRCh37`), `licence_note` (one sentence pointing to `PGX_DATA.md`) |
| `counts` | `genes`, `sites`, `snv_sites`, `non_snv_sites`, `lifted`, `ref_verified`, `inverted_sites`, `skipped_alleles` (definition-less, with names), `skipped_structural`, `single_variant_dropped_sites`, `single_variant_dropped_alleles`, `drug_pairs`, `pairs_without_guideline_url`, `non_numeric_activity_alleles` (object gene -> count) |

Legacy `disclaimer` keys are ignored.

### Genes

`genes` is an object keyed by gene symbol, each with:

- `site_rsid` (single-variant genes only): the one defining site the gene is reduced to, a
  per-gene constant in the build script (`SINGLE_VARIANT_SITES = {"VKORC1": "rs9923231", "ABCG2":
  "rs2231142", "CYP4F2": "rs2108622"}`) and written into the bundle. See "Single-variant
  reduction" below.
- `kind`: `"diplotype"` (CYP2C19, CYP2C9, TPMT, NUDT15, SLCO1B1, DPYD, CYP3A5, UGT1A1) or
  `"single_variant"` (VKORC1, ABCG2, CYP4F2) (D9).
- `lookup`: `"function_pair"` or `"activity_score"` (from CPIC `gene.lookupmethod`; CYP2C9 and
  DPYD are `activity_score`, the others `function_pair`; CYP2C19 and SLCO1B1 are `function_pair`,
  not activity score, per research §Gene table).
- `reference_allele`: name of the allele with CPIC `matchesreferencesequence` true (CYP2C19
  `*38`, DPYD `Reference`, VKORC1 `rs9923231 reference (C)`). Never assumed to be `*1`.
- `display_notes`: where the CPIC reference name differs from the familiar one, a one-line note
  (CYP2C19: CPIC's reference row is `*38`; the familiar `*1` is a one-variant allele).
- `sites`: ordered list (see below).
- `alleles`: object `name -> {function, activity, defs, structural}` (see below).
- `phenotypes`: lookup from function pair (or canonical activity-score string, including CPIC's non-numeric
  key such as `n/a`) to phenotype name. A pair CPIC's lookup does not cover is present with an
  explicit `null` value, and `phenotype_gaps` maps that key to a reason (build step 8); the loader
  accepts an explicit null and rejects only an absent key.
- `drugs`: list of `{drug, rxnorm, level, guideline_name, guideline_url, classification,
  recommendation, implication, other_genes}`. Only pairs with CPIC level `A`, `A/B` or `B` are bundled (D2; an `A/B` pair counts
  as both and is kept; the 52 pairs in research are A, A/B and B together), with `guideline_url`
  null when CPIC has none (such a pair is kept, shown without a link, and counted in
  `counts.pairs_without_guideline_url`).
  `classification` is built from `/recommendation_view` rows of the pair (drug x lookupkey x
  population). Deterministic collapse: only rows whose `lookupkey` names exactly this gene are
  used; if any row of the pair has a `lookupkey` naming more than one gene (CYP2C19+CYP2D6
  tricyclics, CYP2C9+HLA-B phenytoin), `classification` is omitted for the whole pair and
  `other_genes` lists the other gene symbols (the tool adds the fixed caveat "the guideline also
  depends on <genes>, which this tool does not call"). Otherwise `classification` maps each
  phenotype (or activity-score) key to a per-population map `{population: classification}`
  (`general`, `pediatrics`, `CVI ACS PCI`, ...; values Strong, Moderate, Optional, No
  Recommendation, as CPIC publishes). For `activity_score` genes (CYP2C9, DPYD) numeric keys are
  written through `canonical_score` (see "Activity-score key form"); the bundle-integrity test
  asserts every numeric classification key of CYP2C9 and DPYD is in canonical form and is a key of
  that gene's `phenotypes` lookup. At response time a key whose populations all agree is
  returned as the single string, otherwise as the per-population map. Absent where CPIC has no
  row (warfarin); `other_genes` is `[]` when none.
- `activity_value_note`, `phase_note` where CPIC gives one (DPYD).
- `skipped_alleles`: alleles CPIC lists without defining variants (NUDT15 `*2` today) and
  structural alleles (`*36`, `*37`, `*42` of CYP2C19; `*48`, `*49` of SLCO1B1), each with the
  reason. They are never used for matching (research pitfall 4).

### Sites

Each site: `id` (`chr:pos37:ref37`), `chrom` (bare, e.g. `10`), `pos37`, `ref37`, `alts37`
(list; more than one for multi-allelic STR sites), `min` (object alt -> trimmed `[ref, alt]`, see "Minimal forms"), `rsid` (nullable), `grch38` (`chrom`, `pos`,
`ref`, `alt` as taken from PharmCAT's positions VCF), `type` (`snv` or `indel`), `repeat` (true
for the UGT1A1 TA repeat rs3064744 and NUDT15 rs746071566), `inverted` (true when the GRCh37
reference base differs from the GRCh38 reference base **and** equals a base some allele
definition uses), `verified` (true when `ref37` equals the base(s) the GRCh37 sequence source returns at the lifted
position over the full REF length). At an inverted site the positions-VCF REF (GRCh38) is expected
to differ from GRCh37 and is not compared; `ref37` is taken from the sequence source and checked
against it, so inverted sites are `verified: true` and are counted in `counts.ref_verified`. On a
successful build every site is verified, so `counts.ref_verified == counts.sites`
(`== counts.lifted`), directly comparable with research's 595 + 13.

- Coordinates and REF/ALT are plus-strand VCF representation, left-aligned with anchored indels
  (`bcftools norm` semantics), so rows join at `(chrom, pos37)` with no run-time lifting or
  complementing. Allele equality is decided **under normalisation** (next bullet), because a
  genome normalised per record (`bcftools norm -f ref -m -any`, or a plain biallelic DeepVariant
  call) stores each ALT of a multi-allelic indel/repeat site in its own minimal form, while the
  positions VCF keeps the shared-REF form (`CAT > C,CATAT,CATATAT`; `AGGAGTC > A,AGGAGTCGGAGTC`).
- **Minimal forms (`min`).** For every site the build stores, per `alt` in `alts37`, the trimmed
  minimal pair `min[alt] = [ref, alt]`: strip the shared suffix of `(ref37, alt)` while both
  strings keep at least one base. The leading anchor base at `pos37` is never trimmed, so POS
  never moves (a left-aligned input has no further removable prefix; the build fails naming the
  site if the two strings still share a second leading base). Examples: UGT1A1 `CAT>CATAT` is
  `C>CAT` (TA7) and `CAT>CATATAT` is `C>CATAT` (TA8); the deletion `CAT>C` is already minimal and
  keeps its long REF; NUDT15 `AGGAGTC>AGGAGTCGGAGTC` is `A>AGGAGTC`; an SNV is its own minimal
  form. The build computes the strings from the positions VCF, prints them, and the tests pin
  the built values. The same trimming function is applied at call
  time to each genome row's own `(R, A)`; a row matches allele `alt` when its raw `(R, A)` equals
  `(ref37, alt)` or `min[alt]`, or its trimmed `(R, A)` equals `min[alt]`.
- The bundle stores the **GRCh37 plus-strand reference base** per site (`ref37`). The tool never
  falls back to "the CPIC reference allele's base" (research §Inverted sites): a site with no row
  is homozygous `ref37`, and that is matched against the definitions afterwards. The inversions
  therefore need no special case at call time.

### Allele definitions

`alleles[name].defs` maps `site id -> allele string`, where the string is a VCF allele at that
site (`ref37` or one of `alts37`) or, for a CPIC IUPAC wildcard, a sorted string of the allowed
alleles joined by `|` (CYP2C19 `*2` has `R` at rs12769205, rs58973490, rs3758581, so `A|G`).

- **Reference allele: dense.** The gene's `reference_allele` stores a def at **every** site of the
  gene: the literal GRCh38 reference allele of that site (`grch38.ref`; for an indel/repeat site the
  VCF REF string the CPIC reference value maps to, see below). It is never "missing means same as
  reference", which would be circular, and never defaults to `ref37` (wrong at inverted sites).
- **Other alleles: sparse.** A site missing from a non-reference allele's `defs` means "same as the
  reference allele's def at that site" (PharmCAT's blank-defaults-to-reference rule), resolved at
  load into a dense table.
- Definition strings keep the **literal base** CPIC/PharmCAT use; nothing is complemented or
  rewritten at inverted sites. They are valid because step 5 builds `alts37` to contain every such
  base (`alts37 = ({ref38} U alts38) - {ref37}`).
- **Indel/repeat mapping (13 non-SNV sites), from the CPIC API plus the positions VCF only (D1; no
  PharmCAT translation JSON, so no `cpicToVcfAlleleMap`).** The positions VCF gives, per site,
  GRCh38 REF and the ALT list; CPIC gives, per allele and site, a `variantallele` string. Map each
  distinct CPIC string to exactly one of `{REF} U ALTs` by these rules, in order:
  1. the string equals CPIC's value for the gene's reference allele at that site -> REF;
  2. `del` or `del<bases>` -> the unique ALT shorter than REF (if bases are given, they must equal
     the bases REF has and that ALT lacks);
  3. `ins<bases>` or `dup<bases>` -> the unique ALT longer than REF whose extra bases equal
     `<bases>` (`dup` of the preceding bases counts the same way);
  4. a repeat-count form such as `TA(7)` -> the unique allele among `{REF} U ALTs` whose length
     equals `len(REF) + (n - n_ref) * len(unit)` where `n_ref` is the count in CPIC's reference
     value and the unit is the repeated string; its sequence must consist of the same repeat.
  5. a string that is already a literal VCF allele present in `{REF} U ALTs` maps to itself.
  A string matched by zero or by more than one candidate is a **build failure** naming the site and
  the CPIC string (exit 1). The build prints the full string-to-allele mapping for the 13 sites.
- **Activity-score key form.** Numeric activity scores are summed with `decimal.Decimal` (never
  float) and keyed by one canonical string: the normalised plain-decimal form with `.0` appended
  when integral (`"0.0"`, `"0.5"`, `"1.0"`, `"1.5"`, `"2.0"`). The function `canonical_score(value)`
  is defined once in `pgx.py` and imported by `build_pgx_data.py`; the build writes every numeric
  key of an `activity_score` gene's `phenotypes` lookup **and every numeric key of its
  `drugs[].classification` maps** through it (CPIC's `recommendation_view` lookupkeys such as `"2"`
  or `"1.50"` are never stored verbatim), and non-numeric keys (`n/a`) are
  kept verbatim. Allele `activity` strings stay verbatim.
- `function` is CPIC's `clinicalfunctionalstatus` verbatim (for example `Normal function`, `No
  function`, `Decreased function`, `Increased function`, `Uncertain function`).
- `activity` is CPIC's `activityvalue` stored **verbatim as a string** for `activity_score` genes: a
  decimal such as `"1.5"` or a non-numeric value such as `"n/a"` (CPIC publishes it for
  uncertain/unknown-function alleles in CYP2C9 and DPYD). An allele is "numeric" iff its `activity`
  parses as a decimal. The build fails only when CPIC's field is absent altogether (key missing),
  not when it is non-numeric; it prints the count of non-numeric-activity alleles per gene.
  `structural` marks alleles excluded from matching.

### Validation at load

A bundle failure never raises at import and never crashes a call. The loader returns a fatal
message for: file missing, unreadable, not JSON, wrong shape, `schema_version` newer than the
code, no genes. It drops (and counts, for `notes`) a single malformed gene (a site missing
`chrom/pos37/ref37/alts37`, an allele with no `function`, an activity-score allele whose `activity` key is absent (an explicit
non-numeric value such as `"n/a"` is accepted), a `defs` key naming an unknown site, an allele
string not in `{ref37} ∪ alts37` or a valid wildcard set, a reference allele without a def at every
site, a `phenotypes` lookup whose key set is **absent** for a pair of the gene's own functions; an
explicit `null` entry is accepted, consistent with build step 8). The tool then returns
the clear message of "Errors and degradations".

### Single-variant reduction (VKORC1, ABCG2, CYP4F2)

CPIC defines CYP4F2 with 23 alleles over 20 sites (and one structural allele, `*16`), and lists
an unphased `*1/*4` vs `*2/*3` ambiguity; the v1 report reads only rs2108622 (D9). The build
therefore **reduces** each single-variant gene to its `site_rsid` (constant above) by one rule:

- Sites: only the site whose `rsid` equals `site_rsid` is kept; the build fails if it is absent
  or not unique.
- Alleles kept: the gene's reference allele, and the one allele whose own (sparse) `defs`
  consist of exactly that site (CYP4F2 `*3`, if CPIC defines it that way; the build fails
  naming the gene if zero or several alleles qualify). Every other allele and site is dropped.
- Labels: each kept allele gets `label = "<rsid> reference (<base>)"` or `"<rsid> variant
  (<base>)"` computed from its def at the site; CPIC's own allele name is kept as `cpic_allele`.
  VKORC1 and ABCG2 get the same computed labels (matching the names CPIC publishes for them);
  CYP4F2 has no such CPIC names, so the computed label is what the user sees.
- Accounting: dropped sites and alleles are counted per gene in `counts.single_variant_dropped_sites`
  and `counts.single_variant_dropped_alleles` (objects gene -> count), recorded with the dropped
  names in `skipped_alleles`, and described in `PGX_DATA.md`.
- Caveat: a result for CYP4F2 (and the other two) always carries "only <rsid> is read; the gene's
  star alleles are not called, and CPIC alleles defined by other sites are not assessed".

### Drug relevance predicate (one rule, used by every `drugs` list)

A bundled pair is **relevant to phenotype P** of its gene iff, with `key(P)` the phenotype name
(`function_pair` genes) or the canonical activity-score string (`activity_score` genes):
(a) the pair has no `classification` (warfarin; any pair with `other_genes`, whose per-phenotype
rows were omitted) so no phenotype can be excluded; or (b) `classification[key(P)]` exists and its
value (or any population's value, when per-population) is not `No Recommendation`. A pair whose
`classification` lacks `key(P)` or is `No Recommendation` in every population is not relevant.
Pairs under (a) are listed without a `classification`, as today. This is a pure function of the
bundle; a Normal Metabolizer therefore lists only pairs CPIC actually gives a recommendation for.

**`activity_score` diplotype genes (CYP2C9).** Recommendations are keyed by score, and one
phenotype can span several scores (Intermediate Metabolizer covers 1.0 and 1.5). For these genes
`key(P)` is evaluated **per distinct candidate score key** (the `canonical_score` strings of the
consistent diplotypes, or `n/a`), not per phenotype name. When all candidates share one score key
this is the ordinary case. When they differ, even if `phenotype` is set because the phenotype
agrees, `drugs` is the union of pairs relevant to at least one score key, and each entry carries
`applies_to_scores` (the score strings for which the predicate holds) with `classification`
reported per score where bundled; `drugs_note` says the list spans several activity scores. For
`function_pair` genes `applies_to_phenotypes` is used as before.

## Build script: `build_pgx_data.py` (development time, repo root)

Style follows `build_pop_freq.py` / `build_genome_summary.py`: exit codes 0 success, 1 runtime
failure (network, source shape, verification mismatch), 2 usage error; idempotent; prints what it
did. It is run by a developer, never by the server. **The tool never calls an outside service.**

1. **CPIC.** From `https://api.cpicpgx.org/v1/` (throttled to at most 2 requests per second,
   responses cached in a download directory): `/gene` (`lookupmethod`, chromosome),
   `/allele_definition` with nested `allele_location_value(sequence_location)`, `/allele`
   (function, activity value), `/gene_result` and `/gene_result_lookup` (function pair or
   activity score to phenotype), `/pair_view` (gene-drug pairs, CPIC level, guideline name and
   URL, RxNorm id), and `/recommendation_view` read for `classification`, `recommendation` and
   `implication` per phenotype key (O12). Record the CPIC release (from the cpic-data
   repo's latest release tag) and the date accessed.
2. **Positions.** Normalised GRCh38 REF/ALT per defining position from PharmCAT's
   `pharmcat_positions_<ver>.vcf` (release asset, `--pharmcat-positions` path or download into the
   download directory). Record the PharmCAT version. **Join rule.** CPIC sites are joined to
   VCF rows on GRCh38 `(chrom, position)` taken from CPIC's `sequence_location` (never on rsID,
   which can be missing or merged). The CPIC API is live while the VCF is a pinned release, so
   version skew is expected (research pitfall 5). A CPIC defining site with **no VCF row** is a
   **build failure** (exit 1) naming the site (gene, chrom, GRCh38 position, rsID if any), the CPIC
   version and the PharmCAT positions version, so the developer re-pins `--pharmcat-positions`
   rather than the build guessing REF/ALT. There is no SNV-only fallback and nothing is dropped
   silently: because no site is ever dropped, no allele can be matched on a remainder of its
   sites. (If the owner later wants a tolerant mode, an allele whose definition uses a dropped
   site must be skipped and counted in `skipped_alleles`, never matched on its remaining sites;
   that mode is out of scope.) A VCF row that no CPIC v1-gene site uses is ignored. Allele definitions are derived from CPIC and
   the positions VCF only, never from PharmCAT's translation JSON, including its
   `cpicToVcfAlleleMap` (D1, research §PharmCAT: avoids an MPL-2.0 derivation); indel wording is
   mapped by the rule in "Allele definitions".
3. **Lift.** Lift every defining site with the UCSC `hg38ToHg19.over.chain.gz` chain (`--chain
   PATH`, default `config.liftover_chain_path()` which honours `$LIFTOVER_CHAIN`; when the file is
   absent the build downloads the UCSC chain into the download directory and uses it), using the
   same library as `_lift_to_grch37` (read it before reuse; if its signature does not fit
   the build, call the library directly rather than editing `tools.py`). A site that does not lift
   1:1 to the plus strand is a build failure naming the site.
4. **Verify.** Check every lifted `ref` against GRCh37: `--fasta PATH` (a local indexed GRCh37
   FASTA such as `ref/GRCh37_chr.fa.gz` from `prepare_reference.sh`) when given; otherwise the
   public Ensembl GRCh37 endpoint (`POST https://grch37.rest.ensembl.org/sequence/region/human`,
   throttled, batched). A mismatch between the lifted GRCh38 REF and the sequence source is fatal unless the site is a recognised inversion (step 5); an inverted site is verified by its `ref37` equalling the source and counts in `ref_verified`.
   Indels are verified at their lifted anchor over the full REF length.
5. **Inverted sites (D6).** `alts37` is derived for every site as `({ref38} U alts38) - {ref37}`
   (a no-op where `ref37 == ref38`). At an inverted site the positions VCF gives GRCh38 REF/ALT
   (rs3758581 `A>G`) while the GRCh37 genome row is `G>A`; `ref37 = G`, `alts37 = {A}`, and
   allele definitions keep the literal base (the reference allele's def is `A`), so every allele
   string lies in `{ref37} U alts37`. Where the GRCh37 reference base differs from the GRCh38
   reference base, the build sets `inverted: true` if the GRCh37 base is a base used by some allele
   definition at that site, and records it; a differing base that no definition uses is a build
   failure. Which sites are inverted is a result of the build, never hard-coded in the tool. Known
   from the research and pinned by a test: CYP3A5 rs776746, CYP2C19 rs3758581, DPYD rs1801265.
   Any additional inverted site found is added to the test's expected list deliberately, with a
   note in `PGX_DATA.md` (the test fails otherwise, so a CPIC update that adds one is noticed).
6. **Scope filter.** Only the 11 v1 genes are written (D9). Definition-less alleles and structural
   alleles are skipped, counted and listed in `skipped_alleles`.
7. **Output.** Write `mcp_server/pgx_panel.json` atomically (temp file then rename). Print: gene
   count, SNV and non-SNV site counts, lifted count, REF-verified count, inverted sites,
   skipped alleles, drug pairs bundled per gene, file size in bytes. Comparison target from
   research: 595 SNV sites and 13 indel/repeat sites lifted and verified across the researched
   gene set (which also included genes not in v1), roughly 90 KB for the 9 genes then measured.
   The v1 set here is 11 genes, so counts are reported next to those numbers with any difference
   explained, not forced to match. The bundle size is expected within a factor of 1.5 of 90 KB; a
   larger file is reported, not silently accepted.
8. **Build-time integrity checks** (fail with exit 1): every site has chrom/pos37/ref37/alts37;
   every allele of every v1 gene has a function; every activity-score allele has an `activityvalue` key (non-numeric values are kept verbatim
   and counted per gene, never a failure); every pair of a gene's allele functions that can occur has a phenotype in the lookup
   (a function pair or activity key missing from CPIC's lookup is listed and written as an explicit
   `null` entry with a reason in `phenotype_gaps`, rather than invented; the loader accepts it);
   every indel string maps to exactly one allele (see "Allele definitions"); VKORC1, ABCG2 and CYP4F2 each resolve, after the
   "Single-variant reduction" rule, to exactly one site and exactly two alleles (reference and
   variant) with matching `counts` of dropped sites and alleles; for every site the stored `min`
   forms are computed and every `min` pair is distinct per alt.

**CLI flags** (all in one place): `--fasta PATH` (local GRCh37 FASTA; else Ensembl), `--pharmcat-positions
PATH` (else downloaded), `--chain PATH` (else `config.liftover_chain_path()`, downloaded from UCSC
when absent), `--download-dir DIR` (cache for CPIC responses and downloads; default a fresh directory from
`tempfile.mkdtemp(prefix="pgx-build-")`, printed at start; the build exits 2 if the resolved path is
inside the repository, so downloads can never land in the repo), `--date-accessed YYYY-MM-DD`
(default today; the only source of `provenance.date_accessed`), `--output PATH` (default
`mcp_server/pgx_panel.json`). The scratchpad path `dl/pharmacogenomics/` is the value passed for this
stream's real run only (see "Real run"), not a default.
Prerequisites on the development machine: `ref/` does not exist in the worktree (no chain, no
FASTA), so the chain is downloaded and verification there uses the Ensembl endpoint. `pyliftover`
is present in the test venv.

`mcp_server/PGX_DATA.md` records: what the bundle is, CPIC and PharmCAT versions and dates, how to
rebuild, attribution (CPIC, ClinPGx; the CPIC logo is not reproduced), and the licence position
exactly as the research found it (D1): `cpic-data/LICENSE.md` says CC0 1.0, and its clause 6 points
the API at ClinPGx's data usage policy, whose download licence is CC BY-SA 4.0; the two cannot both
bind the same bytes; the owner decides. PharmVar is not used (terms unreadable). PharmCAT is used
only for normalised positions (MPL-2.0).

## Tool: `pharmacogenomics(gene=None)`

```
pharmacogenomics(gene: str | None = None) -> PgxOut | ErrorOut
```

`@mcp.tool()` over `@tool_guard`, defined in `mcp_server/pgx.py`, registered by one import line
in `server.py` (`from . import pgx as _pgx  # noqa: E402,F401`). The sync worker runs under
`asyncio.to_thread` like other tools, opens `config.connect_ro("genome")` and closes it.

Docstring: opens "Use when ...", at most 2,000 characters after whitespace normalisation, and
every `name(arg=...)` written in it is a real tool and parameter (`tests/test_steering_text.py`
enforces). It names the tool's scope (star-allele phenotypes for the supported genes), says CYP2D6
is reported as not callable, and asks for CPIC's guidance with its source. Clients must
keep published guidance separate from personal instructions and recommend qualified
confirmation before medication decisions.

### Arguments

- `gene`: case-insensitive gene symbol. `None` returns every callable gene plus the full
  `not_callable` list. A symbol in the supported set returns only that gene, and `not_callable` is an empty list. A symbol in the `not_callable` list returns an empty
  `genes` list and that one `not_callable` entry (not an error: the caller asked about a real gene
  and gets the reason). Any other value returns `ErrorOut` (`error_type` `not_found`) whose message
  lists the supported genes and the not-callable ones.

### Result: `PgxOut(Capped)`

`LIST_FIELD = "genes"`. Fields:

| field | content |
|---|---|
| `genes` | list of `PgxGene`, in a fixed order (diplotype genes in D9 order, then single-variant) |
| `not_callable` | list of `{gene, reason}` |
| `bundle` | `{panel_version, cpic_version, date_accessed, pharmcat_version}` |
| `genome` | `{looks_like_wgs, coverage_track, reference_assumption}` where `reference_assumption` is `"coverage_track"`, `"assumed_on_wgs_like_genome"` or `"none"` |
| `notes` | degradations and explanations (Rule 11) |
| `next` | ready-to-call follow-ups |

The response has no `disclaimer` field. The first entry in `notes` states that a
normal result cannot rule out variants outside this panel. The host guidance
explains when to seek qualified confirmation.

Model shape: one `PgxGene` model for all gene kinds. The fields in the tables below are common;
the gene-specific fields are optional on that model (default `None`, omitted or null for other
kinds): single-variant `site`, `cpic_wording`, `phenotype_note`; DPYD `variants_found`,
`normal_variants_observed`, `activity_score`, `activity_label`, `phase_note`; SLCO1B1 `fallback`, `rs4149056_genotype`. `kind` is `"diplotype"` or
`"single_variant"`; DPYD and SLCO1B1 are `"diplotype"` with their optional fields set.

Truncation: `PgxOut` overrides `cap()` (calling the base implementation, then replacing the
`truncation` text). The replacement can be longer than the base note the prefix was measured with,
so after replacing it the override re-measures `len(model_dump_json())`; while it exceeds the
budget and more than one gene remains it sheds one more trailing gene, rebuilds the note to
include that gene and re-measures. If a single gene plus its note still does not fit it returns
the first item, as the base class does for an irreducible result, and the caller hard-errors. The base text says "continue from offset=N",
and this tool has no offset parameter, so when genes are shed the note instead names the omitted
genes and the calls that fetch them, e.g. "omitted CYP4F2, ABCG2: call pharmacogenomics(gene=\"CYP4F2\")
and pharmacogenomics(gene=\"ABCG2\")". A test sets `GENOSCOPE_MAX_RESPONSE_CHARS` low and asserts
the note names exactly the shed genes and that the final serialized length is within
the budget, including a case where the replacement note is longer than the base note (a budget
chosen so the base prefix fits but the longer note does not).

### `PgxGene` (diplotype genes)

| field | content |
|---|---|
| `gene`, `kind` | `"diplotype"` |
| `sites` | `PgxSite` list, compact by default (below) |
| `sites_total`, `sites_measured`, `sites_assumed`, `sites_undetermined`, `sites_not_covered` | integers; `measured + assumed + undetermined = total`; `sites_not_covered` is the plain-`not_covered` subset of undetermined |
| `diplotypes` | list of `{diplotype, function_pair, activity_score, phenotype, score, conventional_call, frequency_note}` for every consistent candidate (`score` is PharmCAT's match score, D17; `conventional_call` is `true` only on the single candidate with the strictly highest score when exactly one has it, and its phenotype is the reported one, D18; `frequency_note` is set on listed alternatives only, D19), ordered by score descending, then natural sort of the diplotype string (digit runs compared numerically, so `*2/*2` precedes `*10/*10`); at most 20 listed |
| `diplotypes_total` | the true number consistent; if above 20 a caveat says the list is truncated and why |
| `phenotype` | string or `null` (rule below); for a SLCO1B1 fallback see that section |
| `phenotype_candidates` | the distinct phenotypes among all consistent diplotypes, with the diplotypes giving each |
| `phenotype_range` | a **string** or null (D12). Set when `phenotype` is null and at least two distinct non-null, non-`Indeterminate` candidate phenotypes exist; else null. Order and format: see "Phenotype range" below |
| `ambiguity` | plain-English sentence when `phenotype` is null or there are several diplotypes; else null |
| `drugs` | list of `{drug, level, guideline_url, classification, recommendation, implication}`, filtered by the "Drug relevance predicate". When `phenotype` is set: the pairs relevant to it. When candidates disagree (D12): not empty unless the predicate excludes every pair for every candidate; the pairs relevant to any candidate phenotype, each entry also carrying `applies_to_phenotypes` (exactly the candidates it is relevant to) and its `classification` per phenotype where bundled. Empty, with `drugs_note`, when: no candidate has a non-null phenotype (phenotype unresolved); the phenotype is withheld under D5 (calling step 6, withheld case); no defining site is determined (step 2a); or the predicate excludes every pair |
| `drugs_note` | string or null; set whenever `drugs` is empty for a reason above, when candidates disagree (the list spans several possible phenotypes), for `activity_score` genes when the candidates' score keys differ (the list spans several activity scores; entries carry `applies_to_scores`), and for the SLCO1B1 fallback; templates in "Confidence vocabulary" and calling steps 2a, 6, 8 |
| `confidence` | closed vocabulary (below) |
| `caveats` | list of strings |
| `next` | list of ready-to-call strings |

**Phenotype range.** `pgx.py` holds a constant `PHENOTYPE_ORDER`, from least to most reduced
function: `Ultrarapid Metabolizer`, `Rapid Metabolizer`, `Normal Metabolizer`, `Possible
Intermediate Metabolizer`, `Likely Intermediate Metabolizer`, `Intermediate Metabolizer`, `Likely
Poor Metabolizer`, `Poor Metabolizer` (`Likely Intermediate` sits immediately before
`Intermediate`, after `Possible Intermediate`; `Likely Poor` sits immediately before `Poor`,
after `Intermediate`; CYP2C19 carries both, research §Sanity targets); `Increased Function`,
`Normal Function`, `Possible Decreased Function`, `Decreased Function`, `Poor Function`
(SLCO1B1); the two series are never mixed within one gene. `Indeterminate` is not placed in the
range (it stays in `phenotype_candidates`). Candidates are sorted by their index in the constant.
Formatting: if every phenotype shares the same last word (`Metabolizer` or `Function`), the range
is the first words joined and the shared word appended once; otherwise the full names are joined;
joiner is `", "` with `" or "` before the last (`"Intermediate or Poor Metabolizer"`, `"Normal,
Intermediate or Poor Metabolizer"`). A phenotype not in `PHENOTYPE_ORDER` never crashes a call: it
sorts after the known ones, alphabetically, and is printed in full. A bundle-integrity test fails if
any non-null value of any diplotype gene's `phenotypes` lookup (and the SLCO1B1 fallback) is
neither in `PHENOTYPE_ORDER` nor `Indeterminate`. The constant must cover every distinct
phenotype string in the built bundle for the 8 diplotype genes; if the real build surfaces a name
not listed here, the implementer extends the constant at a defined position (by the same
severity logic) and says so in the hand-back.

Single-variant genes and DPYD carry the diplotype-table fields as follows: `diplotypes` `[]`,
`diplotypes_total` 0, `phenotype_range` null, `ambiguity` null; `phenotype_candidates` is `[]`
except that DPYD and ABCG2 list their single phenotype when set; `sites_total`, `sites_measured`,
`sites_assumed`, `sites_undetermined`, `sites_not_covered` apply unchanged (single-variant genes
have `sites_total` 1). `drugs_note` applies to them too (DPYD per step 2a and the Drug relevance
predicate; single-variant genes with no phenotype list their link-only pairs).

`PgxSite`: `{rsid, pos37, ref37, alts37, genotype, call, quality, defines}` where `genotype` is
the person's two alleles on the plus strand (for example `"G/A"`), `call` is one of `"measured"`,
`"assumed_reference"`, `"not_covered"`, `"no_call"`, `"conflicting"`, `"unexpected_allele"`, `"ref_mismatch"`,
`quality` is `"ok"`, `"low_confidence"` or `null` (not measured; no dp, gq or filter fields are carried), and `defines` lists the alleles
for which this site is defining (capped at 8 with a count).
For an inverted site the genotype of an assumed-reference row is `ref37/ref37` (for
CYP3A5 rs776746, `C/C`), and the caveat for that site says the GRCh37 reference base is the
star-allele base.

Compact sites rule (keeps a full response under the 50,000-character cap, whatever the genome
type). Without `gene`, `sites` lists only: sites with a stored genome row (any call); undetermined
sites other than plain `not_covered`; and inverted sites (whatever their call). `assumed_reference`
sites, plain `not_covered` sites and track-confirmed reference sites (`measured` with no row) are
reported only as counts (`sites_assumed`, `sites_measured`, `sites_not_covered`); the plain
`not_covered` sites are never listed individually, in `sites` or in caveats. With `gene` set, `sites` holds all defining sites of that
gene. `sites_total`, `sites_measured`, `sites_assumed`, `sites_undetermined` are always the full
counts. Tests (under the cap on `config.max_response_chars()`, all-genes call): the all-reference
WGS-like fixture; a fixture with many variants; a non-WGS fixture with no track (every site
`not_covered`); a non-WGS fixture with a `callable_regions` track covering every site (every
no-row site `measured`). Separately, `gene="CYP2C9"` and `gene="DPYD"` (the largest site lists)
each fit as a single item under the cap.

### Site resolution (per defining site)

Input: bundle site S, the genome connection. Rows are fetched by `chrom IN (bare, 'chr'+bare)` and
`pos = S.pos37`. Each row (REF `R`, ALT `A`, upper-cased) is classified by this ordered list; the
first rule that applies wins (precedent: fun-traits `_classify_site_row`, research pitfall 7):

a. `match`: the row denotes a site allele under normalisation: `(R, A)` equals `(S.ref37, alt)` or
   `S.min[alt]` for some `alt` in `S.alts37`, or the row's own trimmed `(R, A)` (same suffix
   trimming as the build) equals `S.min[alt]`; or `R == S.ref37` and `A` is a placeholder
   (`.`, `<NON_REF>`, `<*>`), which counts as `ref37` at every genotype index. The row's REF
   allele then stands for `ref37` and its ALT for `alt`, whichever form the row used (so UGT1A1
   `C>CAT` and `CAT>CATAT` are the same TA7 allele, and `CAT>C` is the deletion).
b. `ignore`: `(R, A)` equals `(ref37, alt)` or a `min` pair of another bundle site at the same chrom and pos
   (site ids include `ref37`, so an SNV and an indel site can share a POS; that row belongs to the
   other site and is never unexpected here).
c. `ref_mismatch` (logged once per site per process; site undetermined): the first base of `R`
   differs from the first base of `S.ref37` (strand or build mismatch).
d. `unexpected_allele`: `A` is `*` (spanning deletion) or contains a comma (unsplit multi-allelic).
e. `ignore`: an anchored indel at an SNV site (`S.type == snv`, `len(R) > 1` or `len(A) > 1`, and
   `R[0] == A[0] == S.ref37`), or an SNV-shaped row at an indel site whose `R` equals `S.ref37[0]`
   (the anchor base is not itself defining).
f. `unexpected_allele`: anything else (a row whose ALT is no bundle allele in either form: third
   alt, MNV, complex row, a repeat length the bundle does not list).

A longer-REF indel row whose first base equals `S.ref37`'s first base is therefore never a
`ref_mismatch`.

0. **Precedence between rows at one site.** Rows are classified independently. Site outcomes
   are applied in this order: any `ref_mismatch` row makes the site `ref_mismatch`; else any
   `unexpected_allele` row makes it `unexpected_allele`; else the `match` rows are combined (step
   1); `ignore` rows are discarded. A site whose rows all classify as `ignore` has **no matching
   row and no undetermined row** and falls through to steps 2-4 exactly as a site with no rows
   (as fun-traits `_determine_genotype` does).
1. **Rows present.** Each matching row's alleles come from `_gt_alleles(gt, ref, alt)`, each
   mapped to a site allele by rule a; a matching row whose
   `_gt_alleles` result is `None` or does not have exactly two alleles (for example haploid
   `gt` `1`) sets `no_call` (fun-traits treats `len != 2` as no_call; never a het), and an allele
   outside `{ref37} U alts37` sets `unexpected_allele`. Rows are combined as follows: copies of each non-reference **site allele** (not each row alt string) are
   summed across rows, so rows that use different REFs for the same site combine (for example
   `CAT>C` `0/1` plus `C>CAT` `0/1` is one deletion copy and one TA7 copy, genotype `del/TA7`;
   `C>CAT` `0/1` plus `C>CATAT` `0/1` is TA7/TA8); a `0/0` split sibling never conflicts with a non-reference row at the same
   site; if the non-reference copies exceed two (for example `1/1` plus another alt) the site is
   `conflicting` (undetermined); if fewer than two the remaining copies are `ref37`. This
   reconstructs the genotype of a split multi-allelic site (UGT1A1 rs3064744 and NUDT15
   rs746071566 are the cases; research pitfall 8).
2. **No matching row and no undetermined row, `callable_regions` table present.** The track decides, exactly as fun-traits does via
   `_callable_status`: `homozygous_reference` gives `call = "measured"`, genotype `ref37/ref37`;
   otherwise `not_covered`.
3. **No matching row and no undetermined row, no track, genome not WGS-like.** `not_covered`. Nothing is assumed (D5).
4. **No matching row and no undetermined row, no track, WGS-like (`_looks_like_wgs`).** `call = "assumed_reference"`, genotype
   `ref37/ref37`, counted in `sites_assumed` (D5). This holds at inverted sites too: the assumed
   genotype is the GRCh37 base, which for CYP3A5 rs776746 is the `*3` base.
5. **Quality.** A measured call whose row fails `_low_confidence(dp, gq, filter)` has
   `quality = "low_confidence"`; when several rows match, the site is `low_confidence` if
   **any** matching row fails (the cautious reading). `PgxSite` carries only the resulting
   `quality`, not dp, gq or filter. A genome whose `variants` table lacks `dp` or `gq` columns is
   tolerated (guard with `_has_columns`, precedent `_site_rows` in `tools.py`; select the missing
   column as NULL): a missing value is unknown and never low, so such a row is `ok` unless its
   `filter` fails. Sites flagged `repeat` in the bundle are always
   `"low_confidence"` when measured, whatever DP/GQ say (short-read STR genotyping is the weakest
   link, research §Unverified), and carry a caveat naming the repeat.

Undetermined = `not_covered`, `no_call`, `conflicting`, `unexpected_allele`, `ref_mismatch`.

### Diplotype calling (all consistent diplotypes, D7)

For each diplotype gene:

1. Candidate alleles: every allele in `alleles` that is not `structural`. Definitions are the
   dense tables (blanks filled from the reference allele). IUPAC `|` sets match any listed base.
2. Enumerate unordered pairs (with repetition). Keep a pair iff at every **determined** site the two
   definition values can be arranged so that, as an unordered pair, they equal the observed
   unordered genotype (with wildcards, the pair matches if some choice from each allele's set
   gives the observed pair). Undetermined sites are dropped from the test and counted (PharmCAT's
   missing-position behaviour; research §Calling algorithm). At most 94 alleles, so at most 4,465
   pairs per gene: no optimisation is needed.
2a. **No determined site.** When every defining site of the gene is undetermined (typical on a
   non-WGS genome with no track), calling is skipped, not run on an empty test: `diplotypes` is
   empty, `diplotypes_total` 0, `phenotype` and `phenotype_range` null, `phenotype_candidates`
   empty, `drugs` empty with `drugs_note` "phenotype unresolved: no defining site could be read",
   `confidence` `not_determined`, and a caveat gives the undetermined count per the Caveats rule.
   DPYD in the same state: `activity_score` and `phenotype` null, `drugs` empty with the same note.
3. Score each surviving diplotype by **PharmCAT's own rule** (D17; `NamedAllele.initialize`,
   `NamedAllele.scoreForSample` and `DiplotypeMatcher.scoreForSequencePair`), over the determined
   sites only (PharmCAT drops an unread position from the count):
   - each allele scores 1 per site at which its definition row supplies a base. The reference
     allele's row is dense, so it scores the gene's full site count;
   - CYP2C19 `*1` is **also** scored densely, because PharmCAT's `DataManager.fixCyp2c19` copies
     `*38`'s bases into `*1`'s blank cells ("Copy any missing alleles from *1 from *38"). The build
     marks it with `score_dense: true`; matching is unchanged, since a blank already defaults to
     the reference row;
   - a **wobble** cell (an IUPAC definition such as `A|G`) scores 0 when the base assigned to that
     allele copy at that site is the **GRCh38 reference** base, and 1 otherwise;
   - the diplotype's score is the best-scoring arrangement of each site's two bases across the two
     gene copies (sites are independent, so the maximum is taken per site).
   With this rule the CYP2C19 `*2` heterozygote scores `*1/*2` 38 against `*2/*35` 4, matching
   PharmCAT's `docs/Disclaimers.md` Table 2. Every Table 1 and Table 2 row that covers a v1 gene is
   pinned as a test with the expectation hand-written from that document.
4. Report **every** surviving diplotype (up to the listing cap), ordered by score then natural sort.
   When exactly one candidate has the top score it is flagged `conventional_call: true` and **its
   phenotype is reported** (D18): it is the call a standard pharmacogenomic tool makes from unphased
   data, and what a clinical laboratory working from the same genotypes would report. Then
   `confidence` is at most `moderate`; `phenotype_range`, `phenotype_candidates` and every other
   candidate stay in the response; `ambiguity` carries the fixed sentence that the unphased calls
   also fit the alternatives; `drugs` are listed for the reported phenotype with the alternatives'
   phenotypes named in `drugs_note`. When the top score is **tied**, `phenotype` stays null as in
   D12 and drugs are listed per candidate phenotype. The D5 withholding rule still wins: if the
   reported phenotype would be the gene's normal phenotype and any defining site could not be read,
   `phenotype` stays null and drug guidance is not listed.
   Each listed **alternative** candidate carries a templated `frequency_note` naming its rarest
   allele's CPIC frequencies by population group (D19, display only - frequencies never change a
   call, a score or an order; the words "improbable" and "most likely" are never generated).
5. Map each diplotype to a function pair (the two alleles' `function` values, order-normalised)
   and to a phenotype through the bundled lookup (`function_pair` genes), or sum the two alleles'
   activity values (with `Decimal`) and map `canonical_score(sum)` through the lookup (`activity_score` genes: CYP2C9;
   DPYD uses its own path). `activity_score` is returned as a string such as `"1.5"`. If either
   allele's `activity` is non-numeric (`n/a`), the diplotype is not summed: its lookup key is
   CPIC's non-numeric key (`n/a`), expected to map to Indeterminate, `activity_score` is that
   key, and a caveat names the allele. A function pair or score key with a `null` or absent lookup
   entry has `phenotype: null` for that candidate and a caveat.
6. **Phenotype rule.** `phenotype` is set only when all consistent diplotypes map to the same
   non-null phenotype (consequence: a real CYP2C19 `*2` heterozygote, het at both rs4244285 and the
   `R` wildcard site rs12769205, fits `*1/*2` and `*2/*35`, so `phenotype` is null; `phenotype_range` and `drugs` still
   carry the candidates per D12), **and** (D5) either no defining site is undetermined or that phenotype is
   the gene's normal phenotype (defined next). Otherwise `phenotype = null`, the distinct
   candidates are listed in `phenotype_candidates`, and `ambiguity` explains in plain words: for
   example "Two diplotypes fit these unphased calls: *1/*3A (Intermediate Metabolizer) and
   *3B/*3C (Poor Metabolizer). Unphased data cannot tell them apart, so no single phenotype is
   given." **Withheld case** (all consistent diplotypes agree on the all-normal phenotype but a defining site is undetermined): `phenotype` null; `phenotype_candidates` holds that one phenotype with its diplotypes (so the reader sees what the determined sites imply); `phenotype_range` null; `drugs` is **empty** (listing drugs for a "normal" phenotype that is being withheld would imply the result); `drugs_note` is "phenotype withheld: sites <ids per the Caveats rule> could not be read, so a normal result cannot be concluded; drug guidance is not listed". When the cause is undetermined sites the sentence says that these sites could not be
   read and that a normal result cannot be concluded. The ambiguity text also explains in one or two plain sentences why the data cannot tell (the two variants may sit on the same or on different copies of the gene) and that a clinical test can. **Normal phenotype (one derivation, from the data, not a name):** for a `function_pair` gene it is
   the bundled `phenotypes` lookup value for the pair (`Normal function`, `Normal function`); for an
   `activity_score` gene it is the lookup value for `canonical_score` of twice the reference
   allele's activity. The D5 withhold applies when the agreed phenotype equals that value. The
   DPYD path's "all-normal phenotype" (step 4 of its section) is this same definition.
7. **No candidate survives** (for example three distinct alleles observed at one site, an observed
   allele that no definition uses, or calls that only fit a skipped structural allele): `diplotypes`
   is empty, `phenotype` null, `confidence` per the ladder (`not_determined`; SLCO1B1 may fall back, below), caveat "no known allele pair fits the
   calls; this can mean a rare allele the panel does not define or a calling error". No default is
   substituted.
8. **Drugs.** For the called phenotype P, list the gene's bundled drug pairs that are **relevant to P** under "Drug relevance predicate" (not all of the gene's pairs): drug, CPIC level
   (`A`, `A/B` or `B`), guideline URL, and `classification` for that phenotype/score key when bundled
   (string if all populations agree, else the per-population map; absent otherwise or when the pair
   has `other_genes`, never an empty string; with `other_genes`, the fixed caveat is added).
   When candidates disagree (D12), list the pairs relevant to at least one candidate phenotype, each with
   `applies_to_phenotypes` = exactly the candidate phenotypes for which the predicate holds (so a pair can apply to only some candidates); `drugs_note` says the list spans several possible phenotypes.
   For `activity_score` genes (CYP2C9) relevance and `classification` are evaluated per distinct
   candidate score key (see "Drug relevance predicate"); when the score keys differ, `drugs` is the
   union with `applies_to_scores` on each entry and `drugs_note` says the list spans several activity
   scores, even when `phenotype` is set.

### SLCO1B1 fallback (D8)

Applies when SLCO1B1 has no surviving star diplotype, or only candidates that all lack a phenotype,
**and** rs4149056 is determined (measured, track-confirmed or assumed reference). If rs4149056 is
undetermined there is no fallback: `confidence` `not_determined`, `phenotype` null.

- Interpretation derived from the bundle, not code: treat the rs4149056 `T` allele as having the
  `function` of the allele whose def at rs4149056 is `T` and no other defining variant (the
  reference allele, `*1`), and `C` as having the function of `*5` (the allele defined by `C` at
  rs4149056 alone); build the function pair per genotype (`T/T`, `T/C`, `C/C`), order-normalise it
  and run it through the bundled `phenotypes` lookup. If either allele cannot be found uniquely
  in the bundle, no fallback is made.
- The result carries `fallback = {site: "rs4149056", genotype, function_pair, interpretation}`;
  the top-level `phenotype` stays **null** (the star-level phenotype is unresolved) and the
  interpretation lives only inside `fallback`, with a caveat that it follows PharmCAT's fallback.
  `drugs` are listed from the fallback interpretation only when its phenotype is non-null (the
  `drugs_note` says the drugs come from the single-site fallback); otherwise empty.
- On an `assumed_reference` rs4149056 (WGS-like, no row) a `T/T` fallback may report the normal
  interpretation: D5 permits assumption on a WGS-like genome and the assumed count and caveat are
  shown; only an undetermined site withholds it.
- `confidence` is `low` whenever the fallback is used. `rs4149056_genotype` is also shown when star
  candidates exist, so the key site is always visible. SLCO1B1's heavy unphased ambiguity (research
  §Classic ambiguities) is returned as candidates with `phenotype: null` when they disagree; this
  is not a fallback condition.

### DPYD path (D8)

DPYD is not diplotype-called and **never** gets a diplotype string; its `diplotypes` is always
empty and it has its own confidence entry condition (ladder below).

1. Resolve every defining site as above. **What counts as a DPYD variant:** a copy whose allele
   differs from the CPIC reference allele's def at that site (the GRCh38 reference base), **not**
   from `ref37`. At the inverted rs1801265 (c.85T>C) an all-reference GRCh37 genome has `G/G`,
   which differs from the CPIC reference def, so it is c.85T>C homozygous and is listed in
   `normal_variants_observed`; a genome with an `A` row there (the CPIC reference base) reports
   fewer variant copies. **Mapping a site allele to a DPYD allele:** a copy maps to the allele(s) whose def at that
   site equals the copy's allele, and a site shared by several alleles contributes **one copy**,
   never one per allele that uses it. For a DPYD allele with one defining site the copy is variant
   whenever it differs from the reference def there. The build prints every DPYD site used by more
   than one non-reference allele (in the v1 data, rs75017182) and fails if CPIC defines a
   multi-site allele other than HapB3, so the case cannot arise silently. **rs75017182 / HapB3:**
   CPIC defines two alleles using rs75017182 C: the single-site `c.1129-5923C>G` (decreased
   function, activity 0.5) and the two-site `c.1129-5923C>G, c.1236G>A (HapB3)` (decreased
   function, 0.5; rs75017182 C plus rs56038477 T). rs56038477 belongs to HapB3 only. Rules:
   (a) when rs75017182 is determined it alone decides the copy count (PharmCAT's rule, research
   §Phenotype assignment): each non-reference copy counts once at 0.5. (b) The reported name is
   HapB3 when rs56038477 is determined and carries T on at least as many copies as rs75017182
   carries C, otherwise `c.1129-5923C>G`. (c) Intronic variant with exonic reference is CPIC's
   defined allele `c.1129-5923C>G`, not a discordance: it adds no caveat and does not cap
   `confidence`. (d) rs56038477 T with rs75017182 determined reference matches no CPIC allele: it
   is not scored, it is not listed in `variants_found`, and a caveat names the unmatched site.
   (e) The exonic proxy is used only when rs75017182 is undetermined: then rs56038477 T copies
   are counted as HapB3 at 0.5 each, with a caveat. `variants_found` lists the defining sites with at least
   one non-reference copy whose CPIC DPYD allele has a non-normal activity value (numeric below
   1.0, or non-numeric), with zygosity and activity. Normal-activity non-reference variants (for
   example c.85T>C, and rs1801265 at its inverted site) are reported in a separate list
   `normal_variants_observed` (genotype and "normal activity, no effect on the score"), so the
   inversion and every other observed defining-site genotype stay visible.
2. **Gene activity score** = the sum of the two lowest allele activity values among the copies
   found, with every remaining copy counted at the reference value (1.0). Two decreased/no-function
   variants are taken as being on different copies (CPIC `notesondiplotype`). A homozygous
   non-reference call counts as two copies of that allele. If a found variant has non-numeric
   activity, no sum is formed: `activity_score` is CPIC's non-numeric lookup key (`n/a`), the
   phenotype is whatever the lookup holds for it (expected Indeterminate), and a caveat names the
   variant; such a variant is never dropped from "two lowest" silently and never counted as 1.0.
   The result lists the variants found and the score, and maps the score to a phenotype through the
   bundled lookup.
3. **Phase caveat.** The caveat states that the data are unphased: if exactly one decreased or
   no-function variant is found, or all calls are homozygous, the score is unambiguous and the
   result says so (PharmCAT's "effectively phased"); with two or more heterozygous
   decreased/no-function variants the score is reported under CPIC's different-copies rule with a
   caveat that this is an assumption and `confidence` is capped at `moderate`.
4. **Undetermined sites.** One set governs both phenotype and confidence: the "sites that define a
   non-normal-activity allele" (every DPYD site whose allele in the bundle has activity below 1.0 or
   non-numeric). If any such site is undetermined: `confidence` is `low`; the score from the
   determined sites is returned as `activity_score` with `activity_label` "at least as low as
   <score>" only if that is what the determined sites imply (the tool does not guess missing
   sites); and a score that would map to the all-normal phenotype is **withheld**: `phenotype`
   null, `activity_score` null, `activity_label` "not determined: sites <ids> could not be read"
   (D5; <ids> by the undetermined-site rule in "Caveats"). `activity_label` is null otherwise. Undetermined
   sites that define only normal-activity alleles do not withhold or lower anything, but are counted
   and shown in caveats. A non-normal score (below the normal phenotype's) is still reported with
   the "at least as low as" label, since further unread sites could only lower it.
5. Output shape: `diplotypes` is empty; the DPYD-specific fields are `variants_found` (list),
   `normal_variants_observed`, `activity_score`, `phenotype`, `phase_note`. Drugs listed are the
   DPYD pairs (fluoropyrimidines) with CPIC level `A`, `A/B` or `B`, the same rule as every other
   gene.

### Single-variant genes (D9)

VKORC1 (rs9923231), ABCG2 (rs2231142), CYP4F2 (rs2108622) return `kind: "single_variant"`:

- `site` (as `PgxSite`), the person's genotype at it, the CPIC allele label for each copy
  (`rs9923231 reference (C)` / `variant (T)`), and `cpic_wording`: the CPIC function or phenotype
  wording the bundle holds for that genotype. ABCG2 carries CPIC's function pair phenotype
  (Normal / Decreased / Poor function) when CPIC's lookup has the pair; VKORC1 and CYP4F2 carry
  no phenotype (CPIC: translation "not applicable to the warfarin guideline") and say so rather
  than inventing one.
- `phenotype` is the CPIC phenotype where one exists, else null with `phenotype_note`.
- `drugs`: the gene's level `A`, `A/B` and `B` pairs with guideline URL; no classification and no
  dose for warfarin. Warfarin is link-only.
- Site resolution is the same as above (assumed reference on a WGS-like genome, labelled and
  counted; undetermined otherwise). Confidence is given by the ladder below.

### Confidence vocabulary

`confidence` is one of exactly four strings, per gene. The kind of gene selects one ladder; within
it the first matching line wins, so each state has exactly one outcome. A **contributing site** is
a `measured` site with a stored row whose genotype has at least one non-`ref37` copy; a `repeat`
site is always `low_confidence` when measured.

**Diplotype genes** (all except DPYD; SLCO1B1 has the fallback line):
1. `not_determined`: no defining site is determined; or no consistent diplotype (step 7) and,
   for SLCO1B1, the fallback does not apply.
2. `low`: SLCO1B1 fallback used (no consistent diplotype or none with a phenotype, rs4149056
   determined); or any defining site is undetermined; or `phenotype` is null for any other
   reason: candidates disagree, or a single consistent diplotype whose function pair or score key
   has a `null` or absent lookup entry (calling step 5). The SLCO1B1 fallback case is the only
   null-phenotype case already covered by the fallback clause. When `phenotype` is null the
   `drugs_note` says why: "phenotype unresolved: no CPIC phenotype is published for <function
   pair or score key>" for a lookup gap (the `phenotype_gaps` reason is appended), or "phenotype
   unresolved: candidate diplotypes disagree" for disagreement (the `drugs` list is still populated per D12 when candidates have phenotypes).
3. `moderate`: more than one consistent diplotype (all agree on the phenotype); or any
   contributing site has `quality = low_confidence`.
4. `high`: otherwise (one consistent diplotype; every site measured or assumed on a WGS-like
   genome; no low-quality or repeat contributing site).

**DPYD** (no diplotypes):
1. `not_determined`: no defining site is determined.
2. `low`: any site that defines a non-normal-activity allele is undetermined. (HapB3 sites
   are no longer a `low` condition: rule (d)'s unmatched site gets a caveat only.)
3. `moderate`: two or more heterozygous decreased/no-function variants (different-copies
   assumption); or any contributing site is `low_confidence`.
4. `high`: otherwise.

**Single-variant genes**:
1. `not_determined`: the site is undetermined.
2. `moderate`: the call is `assumed_reference` (the whole answer rests on the assumption); or the
   measured call has `quality = low_confidence`. (The low-quality rule wins over "high for a
   measured call".)
3. `high`: the call is measured (row, or track-confirmed reference) with `quality = ok`.

A gene with assumed sites on a WGS-like genome can be `high`; the assumed count is still always
shown and a standing caveat says the assumption is unconfirmed (D5, first follow-up reads
RefCall records). On a non-WGS genome with no track nothing is assumed, undetermined sites exist for
nearly every gene, so confidence is `low` or `not_determined` and no gene is called normal.

### Caveats (strings, fixed templates)

Built from templates, no model-generated text. **Undetermined-site rule (one rule for caveats,
DPYD labels and `next`).** A caveat names undetermined sites other than plain `not_covered`
(`no_call`, `conflicting`, `unexpected_allele`, `ref_mismatch`), at most 10 per gene, followed by
"and N more" when there are more; plain `not_covered` sites appear only as one count ("N defining
sites are not covered by this genome"). A site is identified by its `rsid`, or by
`chrom:pos37` when `rsid` is null (10 CYP2C9, 7 TPMT and 2 NUDT15 sites have none). The DPYD label
"not determined: sites <ids> could not be read" uses the same rule (identifiers for non-`not_covered`
sites, count for `not_covered`). Included per gene when true:
the assumed-site count and what it means; the inverted-site note; each low-confidence or repeat
site; undetermined sites per the rule above; the reference-allele display note (CYP2C19 `*38`);
truncated diplotype list; unphased ambiguity; DPYD phase note; SLCO1B1 fallback; "alleles CPIC
defines but this panel skips: N (structural or without defining variants)".

### `not_callable`

Entries `{gene, reason}`: CYP2D6 ("needs copy-number and structural-variant calling (deletions,
duplications, hybrid genes) that SNV calls cannot see; an SNV-only diplotype could hide an
ultrarapid or absent allele, so none is given"), G6PD ("not supported yet: many alleles without
rsIDs and X-linked logic", D3), HLA-A and HLA-B ("need HLA typing; CPIC gives no sequence
definition"), and the other deferred genes with one-line reasons from research (MT-RNR1, CFTR,
RYR1, CACNA1S, NAT2, CYP2B6, IFNL3). This list is a constant in `pgx.py`, held next to the
supported set, and a test asserts the two sets are disjoint and CYP2D6 is present. CYP2D6 is never
emitted in `genes`.

### `next`

Ready-to-call strings only, each naming a real tool and parameter: for a gene with an unresolved
phenotype or low confidence, nothing is invented beyond `pharmacogenomics(gene="TPMT")` style
drill-downs and `query_variant(rsid="rs4244285")` for the defining sites worth checking (for
example undetermined or low-confidence sites), using `query_variant(rsid="rs4244285")` when
the site has an rsID and `query_variant(chrom="10", pos=96541616)` (bare chrom, `pos37`) when
`rsid` is null. Sites that are plain `not_covered` get no `next` entry. A failing `next` build never fails the tool.

### Errors and degradations

- Bundle missing, unreadable, invalid JSON or wrong shape: `pgx.py` defines
  `class PgxBundleUnavailable(GenoscopeError)` with `error_type = "not_available"`
  (`mcp_server/errors.py` is not edited), raised inside the worker and converted by `tool_guard`
  to `ErrorOut` (`error_type` `not_available`) with the message "the pharmacogenomics reference bundle is unavailable
  (<reason>); rebuild with build_pgx_data.py or restore mcp_server/pgx_panel.json", never a crash,
  never partial results. A bad individual gene is dropped and named in `notes` with its validation reason; the rest return. `gene=` naming a dropped gene returns `ErrorOut` `not_available` with that reason (not `not_found`, not an empty `genes` list).
- Genome missing: the existing `NotFound` from `connect_ro("genome")` through `tool_guard`.
- Unknown gene: `not_found` listing supported and not-callable genes (above).
- Response too large: the guard sheds trailing genes; `PgxOut.cap()` writes the note naming the
  omitted genes and the `pharmacogenomics(gene=...)` calls to fetch them (not the base class's
  `offset=` text). `gene=` is the documented way to page.

## Calling at the test-visible edges

Every statement here is also covered under "Tests":

- All-reference WGS-like genome: every diplotype gene resolves from assumed sites. Because the
  bundle stores GRCh37 `ref37`, **CYP3A5 is `*3/*3` (Poor Metabolizer), not `*1/*1`**, and the
  CYP2C19 and DPYD inverted sites likewise place the reference genome on the star-allele that
  uses the GRCh37 base. For CYP2C19, a genome with no row at rs3758581 is `G/G` on GRCh37, the
  `*1` base, so an all-reference genome is `*1/*1`, never `*38/*38`; `*38` (A at rs3758581) can
  appear only when the genome has a row with an `A` at rs3758581. The hand-back lists, per gene, the diplotype (or phenotype/score for DPYD
  and the single-variant genes) an all-reference genome gets, for the orchestrator to check against
  CPIC. Do not assert the expected values in the spec without that check: the tests pin whatever
  the real bundle yields only after a person has compared it with CPIC (see D13).
- A WGS-like genome with no row at a non-inverted defining site is `*1`-equivalent there.

## Tests: `tests/test_pharmacogenomics.py`

Hermetic, against the **real** `mcp_server/pgx_panel.json`; synthetic genomes are small SQLite
fixtures written to a temp file and selected through the `GENOME_DB` environment variable, in the
fixture style of `tests/test_fun_traits.py` / `tests/test_summary_hooks.py`. A WGS-like fixture
is made by setting `meta.total_variants` to at least `_WGS_MIN_VARIANTS` and adding one row on every
autosome (the `_looks_like_wgs` rule), so the 4.87M-row genome is not needed. Each test's docstring
states why the behaviour matters (CLAUDE.md rule 8). No skipped tests; none touches the network.
Required coverage:

1. **All-reference WGS-like genome**, one assertion per diplotype gene that the diplotype equals
   the expected reference diplotype, including: no CYP3A5 rows gives `*3/*3` and Poor Metabolizer
   (and a regression comment on the 86 percent European figure); the CYP2C19 and DPYD inverted
   sites place the genome on their star-allele base; each of those three sites reports
   `assumed_reference` with genotype equal to the bundle's `ref37` pair.
2. CYP2C19 (four cases; each fixture is a WGS-like genome plus the listed rows. Chrom 10, GRCh37
   plus strand; `pos`/`ref`/`alt` are read from the bundle site by rsID, and the test also pins
   that the bundle has rs4244285 `G>A` at 10:96541616 and rs12248560 `C>T` at 10:96521657, so a
   build or lifting error fails the test). No row is written at rs3758581, so the genome is `G/G`
   there, the `*1` base.
   - `*1/*2`: rs4244285 `G>A` gt `0/1`, with rs12769205 (and the other `*2` wildcard sites) left
     with no row. Expected: `*1/*2` is among the candidates; **not** `*38/*2` (`*38` needs an `A`
     at rs3758581).
   - `*2/*2`: rs4244285 `1/1`.
   - `*1/*17`: rs12248560 `C>T` gt `0/1`.
   - `*2/*17`: rs4244285 `0/1` and rs12248560 `0/1`.
   - Realistic `*2` heterozygote: rs4244285 `0/1` **and** rs12769205 `0/1` (`*2` carries wildcard
     `R` there). Expected candidates include both `*1/*2` (Intermediate Metabolizer) and `*2/*35`
     (Poor Metabolizer), so `phenotype` is null, `phenotype_candidates` lists both, and `ambiguity`
     names both (the exact set is pinned from the built bundle after the CPIC comparison). Also (D17, D18): `*1/*2` scores 38 and `*2/*35` scores 4 (PharmCAT Table 2), so `*1/*2` is flagged `conventional_call: true`, `phenotype` is its Intermediate Metabolizer at `moderate` confidence, `phenotype_range` is "Intermediate or Poor Metabolizer" (severity order), `drugs` are listed for Intermediate Metabolizer with Poor Metabolizer named in `drugs_note`, and `*2/*35` carries a `frequency_note`. A tied top score (het at rs4244285, rs12769205 and rs17882687: `*2/*15` and `*2/*35`, both 5) keeps `phenotype` null with `applies_to_phenotypes` on each drug entry. The `conventional_call` candidate is pinned from the bundle and listed in the hand-back, not asserted from outside knowledge. A test-local bundle copy adds a synthetic pair whose `classification` is `Strong` for one candidate phenotype and `No Recommendation` for the other: its entry names only the first, and a pair with `No Recommendation` for both is absent (so the predicate can fail); a Normal Metabolizer `*1/*1` result omits pairs whose Normal classification is `No Recommendation`.
   - `*38` appears only when a row with `A` at rs3758581 is added (`0/1` or `1/1`); the display
     note on the CPIC `*38` reference row is asserted present on every CYP2C19 result.
3. TPMT `*1/*3A` vs `*3B/*3C`: both rows het at rs1800460 and rs1142345 return both diplotypes
   with both phenotypes in `phenotype_candidates` and the `ambiguity` text naming both; `*1/*3A`
   (score 47 against `*3B/*3C`'s 2, PharmCAT Table 1) is the `conventional_call`, so `phenotype` is
   Intermediate Metabolizer at `moderate` confidence and Poor Metabolizer is named as the
   alternative in `drugs_note` (D18). `phenotype_range` formatting is asserted on this and on a three-phenotype case from a test-local bundle, and an unknown phenotype string in a test-local bundle sorts last without crashing.
4. CYP2C9 `*1/*3` with activity score `"1.0"` and phenotype from the bundle lookup.
5. SLCO1B1: fallback to rs4149056 when no star call survives; the rs4149056 genotype shown
   alongside star candidates otherwise.
6. DPYD: on an all-reference GRCh37 WGS-like genome rs1801265 is reported c.85T>C homozygous in
   `normal_variants_observed` (genotype `G/G`, not in `variants_found`); a row with `A` there
   reports one fewer copy; `activity_label` is "at least as low as <score>" with an undetermined
   non-normal site and a non-normal score, and "not determined: sites ... could not be read" when
   the score would be all-normal, with `activity_score` null. A normal-activity variant (c.85T>C) appears in `normal_variants_observed` and not in
   `variants_found`; rs56038477 T with rs75017182 determined reference is not scored, gets a caveat
   only; het C at rs75017182 alone gives score 1.5 with one variant listed as
   `c.1129-5923C>G`; het at both rs75017182 and rs56038477 gives 1.5 listed as HapB3; neither
   case gives 1.0, and intronic variant with exonic reference does not cap `confidence`; a non-numeric-activity allele (if the bundle has one) yields `activity_score` `n/a` and
   no sum; a decreased-function variant (for example c.2846A>T or HapB3) gives the expected
   activity score and phenotype, no diplotype string, and the phase caveat; two het
   decreased-function variants give the sum of the two lowest with `confidence` `moderate`;
   HapB3 falls back to rs56038477 with a caveat when rs75017182 is undetermined.
7. UGT1A1 repeat genotype from split multi-allelic rows in the **minimal forms a per-record
   normalised genome stores** (`C>CAT` for TA7, `C>CATAT` for TA8; positions-VCF shared-REF
   spellings `CAT>CATAT`, `CAT>CATATAT` also accepted) reconstructs `*28/*37`-style genotypes,
   with `low_confidence` and a repeat caveat; three copies across rows yield `conflicting`.
   Mixed forms: `CAT>C` (deletion, long REF) `0/1` plus `C>CAT` `0/1` gives one deletion copy and
   one TA7 copy, not `unexpected_allele` and not a REF mismatch. NUDT15 `A>AGGAGTC` `0/1` resolves
   to the insertion allele, as does `AGGAGTC>AGGAGTCGGAGTC`. A row `C>CATATAT` (a length the
   bundle does not list) gives `unexpected_allele`.
7a. Site-resolution precedence and quality: a site whose only row is an `ignore` row is resolved
   as if it had no row (assumed on a WGS-like fixture); a site with both a `ref_mismatch` row and
   a matching row is `ref_mismatch`; with both an `unexpected_allele` row and a matching row it
   is `unexpected_allele`; two matching rows where one is low-confidence make the site
   `low_confidence`.
7b. Undetermined-site naming: a gene with a `not_covered` majority and one `no_call` site with
   null `rsid` names that site as `chrom:pos37`, the `not_covered` ones only as a count, caps at
   10 with "and N more", and its `next` uses `query_variant(chrom=..., pos=...)` for the null-rsid
   site; the compact-sites fixture stays under the cap.
8. Each single-variant gene (VKORC1, ABCG2, CYP4F2): measured het, assumed reference, and an
   undetermined site; ABCG2 shows its CPIC phenotype, VKORC1/CYP4F2 show none and say why; no
   dose text anywhere in the result. On an assumed-reference result (D15) the gene's text says it
   rests on the absence of a call; no population-frequency guard is applied in v1, and a result
   with no row at any determined site is never `high` (D20).
9. Site-row classification (one case each): an anchored indel at an SNV site's POS is ignored;
   a row belonging to another bundle site at the same POS is ignored; a placeholder ALT row
   (`<NON_REF>`) matches as reference; a `*` ALT row gives `unexpected_allele`; a single-base REF
   differing from `ref37` gives `ref_mismatch` (logged once); a longer-REF indel row with the right
   anchor never logs `ref_mismatch`; a haploid `gt` `1` on a matching row gives `no_call`, not a
   het.
9a. A defining site with a low-confidence call (DP or GQ below the shared thresholds, or a non-PASS
   filter) shows `low_confidence` and lowers `confidence` to `moderate`.
10. A **non-WGS genome** (few rows, no callable track): no site is `assumed_reference`, undetermined
    counts are high, `confidence` is `low` or `not_determined`, and no gene reports a normal
    phenotype. For a gene with **no determined site** (every site `not_covered`): `diplotypes` empty,
    `diplotypes_total` 0, `phenotype` and `phenotype_range` null, `drugs` empty with `drugs_note`,
    `confidence` `not_determined` (never 20 arbitrary pairs). The withheld case is tested on a
    WGS-like fixture (`meta.total_variants` at least `_WGS_MIN_VARIANTS`, so every other defining
    site of the gene is `assumed_reference`) plus one row at a named defining site of TPMT
    (the implementer names the site, e.g. rs1142345) with `gt` `./.`, giving `no_call`; a second
    variant of the test uses a non-WGS genome with a `callable_regions` track covering every TPMT
    site but that one (that site is `not_covered`). Expected: `phenotype` null,
    `phenotype_candidates` has the one normal phenotype, `phenotype_range` null, `drugs` empty,
    `drugs_note` equal to "phenotype withheld: sites <that site's identifier per the Caveats rule>
    could not be read, so a normal result cannot be concluded; drug guidance is not listed". (A non-WGS genome
    without a track cannot build this case: every no-row site is `not_covered`, step 2a applies.)
    A separate CYP2C9 test (real bundle pair if the bundle has a drug whose classification differs
    between two score keys of one phenotype, e.g. 1.0 and 1.5 Intermediate Metabolizer; else a
    test-local bundle) asserts `drugs` is the union with `applies_to_scores` and the "several
    activity scores" `drugs_note` while `phenotype` is set. A fixture whose `variants` table has no `dp`/`gq`
    columns resolves rows as `ok`, not `low_confidence`. A non-WGS genome that has a `callable_regions` table covering the sites resolves
    them as measured (the track decides).
11. `gene=` filter returns one gene with the full site list; lower-case input works; an unknown
    gene returns `ErrorOut` listing supported genes; `gene="CYP2D6"` returns empty `genes` and one
    `not_callable` entry; with no `gene`, CYP2D6 is under `not_callable` with the copy-number
    reason and is never in `genes`.
12. Missing bundle and invalid bundle (`error_type` `not_available`, from `pgx.PgxBundleUnavailable`) (bad JSON, wrong shape, newer `schema_version`) return the
    clear `not_available` message, not an exception; a single malformed gene is dropped and named
    in `notes` with its reason, and `gene=<that gene>` returns `not_available` with the reason
    (not `not_found`).
12a. A single consistent diplotype whose function pair has a `null` lookup entry (use a bundled
   gap if the real bundle has one, else a test-local copy of the bundle with one pair set to
   `null` and a `phenotype_gaps` reason, loaded through the loader): `phenotype` null, `confidence`
   `low` (not `high`), `drugs` empty, `drugs_note` names the gap and its reason.
13. Multiple consistent diplotypes that **agree** on the phenotype report a phenotype, `moderate`
    confidence, and all candidates; more than 20 candidates truncate with a caveat and a true
    `diplotypes_total`.
14. Panel scope appears exactly once in `notes`. The response fits the size
    cap on the four all-genes fixtures and each of `gene="CYP2C9"`, `gene="DPYD"` as a single item
    (see "Compact sites rule"); truncation note names the shed genes under a lowered
    `GENOSCOPE_MAX_RESPONSE_CHARS`; `tests/test_steering_text.py` still passes with the new docstring.

**Bundle integrity tests** (same file): every defining site of every gene has `chrom`, `pos37`,
`ref37`, `alts37`; every non-structural allele of every v1 gene has a `function`; every allele
of an activity-score gene has an `activity` key (non-numeric allowed); for CYP2C9 and DPYD every
`Decimal` sum of two numeric activity values of the gene's alleles, through `canonical_score`,
is a present key of the gene's `phenotypes` lookup (an absent key fails; an explicit null is
reported with its `phenotype_gaps` reason), and `canonical_score` yields `"1.0"` for `1`, `1.00`
and `"1.0"`, and `"0.5"` for `0.50`; `counts.ref_verified` equals `counts.sites` and `counts.lifted`; the reference allele has a
def at every site of its gene; the explicit-null phenotype entries each have a `phenotype_gaps`
reason; the indel mapping tests include a failing unmapped string; every `defs` key names a site of its gene and every
allele string lies in `{ref37} ∪ alts37` or is a valid wildcard set; the set of sites flagged
`inverted` equals the research §Reference-assumed sites list for the v1 genes (CYP3A5 rs776746,
CYP2C19 rs3758581, DPYD rs1801265, and nothing else unless deliberately added); the single-variant
genes each have exactly one site (the one named by `site_rsid`) and exactly two alleles, with the
dropped site and allele counts for CYP4F2 matching `counts`; every site's `min[alt]` pair is
present, recomputes from `(ref37, alt)` by the trimming function, and keeps `pos37`; D9's gene set is exactly the bundle's gene set; the header
carries CPIC version, date accessed and counts that match the body. The integrity tests encode why
(a missing function silently calls an allele normal; a missed inversion flips CYP3A5 for 86
percent of Europeans).

**Build script tests** are limited to what is hermetic: its pure functions (IUPAC expansion,
inversion detection, lift-record parsing, indel allele mapping) get unit tests with literal inputs
in the same test file or a clearly named class; the network and FASTA paths are exercised only by
the real run below.

**Suite**: both commands pass with zero skips, from a baseline of 425 tests and upload 6/6:
`GENOSCOPE_USAGE_LOG=off .../bin/python -m unittest discover -s tests` and
`GENOSCOPE_REQUIRE_AUTH=0 .../bin/python tests/test_upload.py`.

## Real run of the build script

Downloads go under the stream's scratchpad `dl/pharmacogenomics/`, passed as `--download-dir` for this run only (it is not a script default), never in the repo; files over
5 MB are deleted afterwards. The hand-back reports: gene count, SNV and non-SNV site counts,
lifted and REF-verified counts, inverted sites found, skipped alleles, bundle size, CPIC and
PharmCAT versions, and the comparison with research (595 SNV sites and 13 indel/repeat sites
lifted and verified at research time across a larger gene set; about 90 KB for 9 genes), plus
the per-gene all-reference diplotype list above, and **which candidate carries `conventional_call`** for the CYP2C19 `*2` heterozygote (rs4244285 and rs12769205 both het) and for every other research "classic ambiguity" in the v1 genes (TPMT `*1/*3A` vs `*3B/*3C`, SLCO1B1, CYP4F2 is single-site and exempt). Under D17 this is no longer a gate but a pinned test: every PharmCAT `docs/Disclaimers.md` Table 1 and Table 2 row covering a v1 gene is asserted, so a divergence fails the suite rather than the review. If the sequence source was the Ensembl endpoint
rather than a local FASTA, say so (it will be: no `ref/` here). Also report the per-gene count of
non-numeric-activity alleles and the indel string mapping table. No outside service sees genome data (none is involved).

## Observability and docs

- Usage logging comes with `tool_guard`. The unexpected-reference-base log is one error line per
  site per process.
- `specs/mcp.spec.md`: a new subsection under §8 describing the tool, its result, the bundle and
  the D10 wording; §17.A's deferral of guideline prose stays and is cross-referenced.
- `PGX_DATA.md` as above. The moved backlog spec gets one line: "Superseded by
  specs/pharmacogenomics/spec.md".

## Reused helpers

Imported from `mcp_server/tools.py`: `tool_guard`, `_gt_alleles`, `_low_confidence`,
`_looks_like_wgs`, `_callable_status`, `_has_table`, `_has_columns`, `_norm_chrom`, `config.connect_ro`, and
`GenoscopeError`/`NotFound` from `mcp_server/errors.py`. The implementer reads their callers first
(CLAUDE.md rule 7). If importing any of them cannot be done without editing `tools.py` (for example a
circular import with `server.py`), the minimal permitted edit is making that helper importable and
the hand-back says so.

## Open questions

None outstanding. Resolved by binding decisions: CYP2C19 `*2` heterozygote ambiguity (D12 and D18, amending D7: PharmCAT's score (D17) ranks `*1/*2` first, so its phenotype is reported at `moderate` confidence with `phenotype_range`, every candidate kept, CPIC frequencies on the alternatives (D19) and `drugs` for the reported phenotype; a tied top score keeps phenotype null with drugs per candidate phenotype); all-reference diplotypes (D13: tests pin what the real bundle yields, hand-back lists them per gene for the orchestrator to check against CPIC, the three inverted sites pinned independently); reference allele names (D14, D9: CPIC's names as published with the display note, no alias table); population-frequency guard (D15: not applied in v1; every assumption labelled and counted; single-variant genes say explicitly when the result rests on the absence of a call; confirming reference sites from raw caller output is the named follow-up).

Decided without escalation: a CPIC defining site missing from the pinned PharmCAT positions VCF is a build failure (safer than parsing REF/ALT from CPIC HGVS; re-pin the VCF).
