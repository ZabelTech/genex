# Spec: curated fun-traits panel + `fun` lens in `discover`

Status: **implemented.** Additive. One new lens value (`fun`) for the existing `discover` tool,
one new versioned data file (the panel), a loader, and three optional fields on the
`Insight` model. The five older tools, `INSTRUCTIONS`, `GoodBasePrompt`, prompts and
resources are unchanged; the `discover` docstring gets a minimal mention of the lens.
Local data only: no external call at run time, no new build step, no `requirements.txt`
change (SDK stays `mcp>=1.30,<2`, `FastMCP` 1.x API).

Parent spec and style guide: `specs/implemented/insight-discover.spec.md` (its
conventions are binding here: deterministic code ranks and words everything; every
user-facing string comes from a template; each insight has `title`, `why`, `rarity`,
`evidence {grade, basis, pmids}`, `call`, `caveats`, `next`; degradations go in `notes`;
nothing is silently dropped). Builds on [[evidence-tier]], [[ancestry-frequencies]],
[[response-size-limit]].

Files touched: the `# ─── discover ───` section at the end of `mcp_server/tools.py`;
the discover models in `mcp_server/schemas.py`; new `tests/test_fun_traits.py`.
Delivered with the feature by the orchestrator, not written by the implementer (see Panel
handoff): `mcp_server/traits_panel.json` and `specs/fun-traits/panel-exclusions.md`. No
converter script exists. Not touched: the older tools, `tests/test_tools.py`,
`tests/test_discover.py` (see "Existing tests"). After implementation: copy this spec to
`specs/implemented/fun-traits.spec.md` and update `specs/mcp.spec.md` §8.

## Goal

Give the agent an "entertaining" half to `discover`: a small curated panel of
well-replicated, tangible, self-checkable traits (lactose tolerance, caffeine
metabolism, earwax type, bitter taste and the like). `discover(lens='fun')` reports what
the user's genome says about each one, in the same insight envelope as the other lenses,
together with a question the user can answer from their own life ("do you get an upset
stomach from milk?"). The genome makes a prediction the user can check; a hit is
entertaining and builds trust in everything else the agent says.

The SNPedia-based lenses cannot do this job: they only see genotypes where the user
carries a non-reference allele and SNPedia has an entry, ranked by an editor's magnitude,
and fun traits sit below the magnitude those lenses lead with. Often the interesting
answer is the reference genotype, which a variants-only genome does not contain at all.

## Non-goals

- A separate `trait_report` tool.
- Polygenic traits (height, chronotype), multi-SNP prediction models (eye colour
  classifiers), CNVs, repeats, HLA typing, indels (v1 panel entries are single SNVs).
- Anything medical: disease risk, drug response, carrier status. Traits with clinical
  stakes are out of the panel (inclusion rule 2).
- Making `fun` the default lens or a default first page (decided: `fun` is a lens only; no fun insights are blended into other lenses and the default stays `surprising`).
  - Superseded by specs/claim-evidence/spec.md: `highlights` (now the default) blends `fun` items.
- Rewriting `INSTRUCTIONS`, prompts or older tool descriptions.
- Automated verification of panel coordinates and alleles at run time. Strand,
  coordinate and direction-of-effect verification is a curation step (independent
  verification of the research output); the loader enforces structure and internal
  consistency only.
- Selecting or verifying the panel entries. The entries are data delivered by the research
  step after independent verification (`specs/fun-traits/panel.verified.json`,
  `verification.md`) and delivered as the finished shipped panel. This spec defines schema,
  inclusion rules, loader and lens, and the handoff below. The implementer neither curates,
  converts nor edits panel entries.
- A converter script, a rule engine for multi-variant traits (MC1R, ABO), or any run-time
  strand handling.

## Current behaviour (grounded)

- `discover(lens, min_evidence, population, limit, offset)` lives at tools.py:1779 to the
  end. `_DISCOVER_LENSES = ("surprising", "good_news", "risks", "polygenic_extremes")`;
  an invalid lens raises `GenoscopeError` listing `list(_DISCOVER_LENSES)`. The worker
  `_discover` resolves the population with `_discover_population(population, lens)`
  (caller value wins, else inferred superpopulation, else `None` plus a note) then
  dispatches per lens and builds `DiscoverOut`.
- Genome rows: `variants(chrom, pos, rsid, ref, alt, qual, filter, gt, dp, gq, info)`.
  Production stores `chrom` with a `chr` prefix, test fixtures without; `_norm_chrom`
  (tools.py:44) drops the prefix. Ingest PASS-filters and splits multi-allelic records,
  so `filter` is PASS on every stored row and one site can have several rows.
  `_gt_alleles(gt, ref, alt)` (tools.py:95) returns the called alleles or `None` for a
  no-call; `_low_confidence(dp, gq, filt)` is the single low-confidence predicate.
  Position is the join key everywhere; rsIDs can differ between the genome and a source.
- Reference genotype: the genome holds variants only. `_callable_status`
  (tools.py:294) and `_build_callable_lookup` (tools.py:1549) use the optional
  `callable_regions` table (`status='callable'` = sequenced and matches reference). The
  table is usually absent today. The polygenic-score code assumes homozygous reference
  at uncalled sites when the table is absent and flags results `homref_sensitive`.
- Rarity: `pop_freq(rsid, population, genotype, freq)` in `snpedia.db`, genotype label
  plus-strand sorted `A;G`; `_discover_rarity` (tools.py:1981) reads it per genome row and
  emits `Rarity` or the caveat `genotype_not_in_population_table`.
- Evidence so far is a proxy computed from cited paper types (`_grade_from_tiers`,
  `_snpedia_basis`). The panel is the first place with a **claim-level** grade, curated.
- `Insight` (schemas.py:306) has `id, kind, source, title, why, gene, genotype,
  direction, magnitude, percentile, raw_score, rarity, evidence, call, caveats,
  clump_size, next`. `Evidence.pmids` is documented as non-retracted cited PMIDs present
  in the local corpus.
- Deployment: `data/` is a symlink to a volume, so a file under `data/` would never ship.
  The Dockerfile does `COPY . .`, and `.dockerignore` excludes only `data/`, `ref/`,
  `uploads/` and large corpus files, so `mcp_server/traits_panel.json` ships.
- The `discover` docstring is 1093 characters after whitespace normalisation;
  `tests/test_discover.py` asserts `< 1500`.

## Inclusion rules (for maintaining the panel)

A trait is admitted only if all of these hold. They are repeated in the panel file's
`inclusion_rules` string so maintainers see them next to the data.

1. Tangible and self-checkable: the user can answer a plain question about their own body
   or habits.
2. Non-medical or low stakes: no disease risk, drug dosing or carrier status.
3. Common variant: both outcomes occur in practice (minor allele frequency high enough
   that at least two genotypes are common in some superpopulation).
4. Replicated: genome-wide significant in at least two independent cohorts, or a
   functional variant with textbook status. Grade A or B only (see below); anything
   weaker is not in the panel.
5. Callable as an SNV from short-read data (no repeats, CNVs, HLA, indels in v1).
6. Single SNP, outcome determined by the unphased genotype alone.

Popular but unreplicated claims (for example the "warrior gene", oxytocin-receptor
empathy claims) and other non-qualifying candidates are excluded; they and the deferred
candidates are listed with reasons in the delivered `specs/fun-traits/panel-exclusions.md`,
never in the shipped panel.

Claim-level grade, curated: **A** = replicated genome-wide significant association in at
least two independent cohorts with a known functional or well-characterised mechanism, or
a textbook functional variant; **B** = replicated genome-wide significant association
without a characterised mechanism, or replication in a single large cohort plus
independent candidate-gene support. C and D are not allowed.

## Panel file

Path: `mcp_server/traits_panel.json` (UTF-8 JSON, committed to git, shipped in the image).
Not under `data/`.

```
{
  "schema_version": 1,
  "panel_version": "2026-12-10",          // free-form date or tag; maintainer-facing only, never emitted
  "build": "GRCh37",                      // must equal "GRCh37"
  "inclusion_rules": "…",                 // human text, never emitted
  "traits": [ <trait>, ... ]              // curated order; order is the final tiebreak
}
```

Trait entry (all keys required unless marked optional):

| key | type / rule |
|---|---|
| `id` | slug `^[a-z][a-z0-9_]{2,40}$`, unique in the panel |
| `title` | short noun phrase, 1-80 chars ("Lactose tolerance") |
| `category` | one of `taste_food`, `senses`, `sleep`, `sport`, `appearance`, `metabolism`, `immunity` |
| `gene` | optional; if present a non-empty string (after stripping), display only; `null`, empty or whitespace-only, or a non-string is `bad_gene` (omit the key instead) |
| `snp` | `{rsid, chrom, pos, ref, alt, strand}` |
| `outcomes` | `{hom_ref, het, hom_alt}`, each `{label, sentence}` |
| `self_check` | one question, 1-160 chars, ends with `?` |
| `evidence` | `{grade, basis, pmids}` |
| `populations` | non-empty list of unique codes from `AFR, AMR, EAS, EUR, SAS`: superpopulations where the association was established; a duplicate or unknown code is `bad_populations` |
| `caveats` | non-empty list of non-empty strings, no length cap: effect size and how predictive the trait is |
| `curator_note` | optional; if present a non-empty string (after stripping), for maintainers (for example the strand flip relative to the literature); never emitted; `null`, empty, whitespace-only or non-string is `bad_curator_note` |

`snp`: `rsid` matches `^rs[0-9]+$`; `chrom` is an autosome `1`..`22` written without a
`chr` prefix; `pos` is a positive integer, GRCh37; `ref` and `alt` are each exactly one
of `A C G T`, differ from each other, and are alleles on the **GRCh37 plus strand**;
`strand` must be the literal `"+"` (the curator affirms strand explicitly, because a
wrong strand or direction silently inverts the answer; for lactase persistence rs4988235
the literature names alleles on the opposite strand). `hom_ref` means two copies of
`ref`, `hom_alt` two copies of `alt`, `het` one of each.

`outcomes.*.label` 1-40 chars ("Lactase persistent"); `outcomes.*.sentence` 1-220 chars,
one plain sentence ending with `.`. `evidence.grade` is `"A"` or `"B"`; `evidence.basis`
is a non-empty sentence stating what kind of evidence the claim rests on (replicated
GWAS, functional variant, sample sizes), with no terminal-punctuation rule (the emitted
`evidence.basis` is a prefix plus this text, so it need not end with `.`); `evidence.pmids` is a non-empty list of unique
digit strings, each verified by the verification step to support the stated claim.

String rule for every string field (`title`, `label`, `sentence`, `basis`, each caveat item,
`self_check`, `gene`, `curator_note`): a string that is empty after `str.strip()` is invalid
(reason token as listed), and length limits are measured on the **stripped** string; the
raw value is stored and emitted unchanged. `self_check` must end with `?` and `sentence`
with `.`, both checked after stripping.

Panel-level constraints: trait `id`s unique; `snp.rsid` unique and `(chrom, pos)` unique
(v1 has no two traits on one site).

### Panel handoff

The shipped panel is an input delivered with this feature, not something implementation
produces. Before implementation starts, the orchestrator places two finished files in the
worktree, derived from the independent verifier's output (`specs/fun-traits/panel.verified.json`,
`specs/fun-traits/verification.md`; only entries marked keep):

- `mcp_server/traits_panel.json`, written to exactly the schema in "Panel file" above;
- `specs/fun-traits/panel-exclusions.md`: the excluded and deferred candidates, one line per
  candidate, `id or rsID: reason`. It lists MC1R red hair and ABO blood group as "needs a
  model (v2 candidate)".

There is no converter and no `build_panel.py`. After v1 the panel is maintained by hand under
the inclusion rules. The implementer never writes or edits panel entries. If the shipped panel
fails the loader (any skipped entry, or `fatal`), the implementer stops and reports instead of
editing data. If either delivered file is absent, the shipped-panel work stops and reports the
block; loader, lens and tests with synthetic panels may proceed.

Scope decisions that shaped the delivered panel (binding, for the orchestrator and for tests):

- **v1 is single-SNP only; rule-based traits are deferred.** MC1R red hair (allele count
  across 4 SNPs) and ABO blood group (4 variants including a 1-bp insertion where the GRCh37
  reference is the O allele) are not in v1. The spec grows no rule engine for them (a single
  MC1R SNP would tell carriers of other red-hair alleles they have none; a wrong blood group is
  worse than a missing one).
- **Lactase persistence** is a required entry: the delivered panel must contain rs4988235
  (GRCh37 plus strand G>A, chr2:136608646; no other lactase entry substitutes), as the single SNP, `populations = ["EUR"]`, with a caveat that other variants cause persistence
  in East African and Middle Eastern populations and are not tested here. A "non-persistent"
  result outside EUR is also covered by `outside_established_ancestry`. Its `hom_ref` sentence
  must not claim that no known variant was found (a single SNP cannot say that). Testable rule
  (case-insensitive substring match on the `hom_ref` sentence, whitespace-normalised): it must
  not contain any of `none of the known`, `no known`, `any known`, `known lactase`, and it must
  contain `rs4988235` or `this variant`. No shipped text contains `(see rule)`.
- **Alcohol-flush traits** (ALDH2 rs671, ADH1B rs1229984) ship if the verifier kept them.
  Outcome texts stay about flushing and tolerance; one brief honest caveat per entry is allowed;
  no disease-risk statistics appear in panel text. These and lactose are the only "everyday and
  benign health flavour" exceptions to inclusion rule 2.
- **Direction of effect.** At several panel sites the GRCh37 reference allele is the trait or
  minor allele (ADH1B rs1229984, ACTN3 rs1815739, SLC24A5 rs1426654, asparagus rs4481887, OR5A1
  rs6591536). Outcomes are keyed by ref/alt genotype, never by "has the variant", and at these
  sites most people have a homozygous-alt row.
- **Strand.** Several panel SNPs are palindromic (A/T or C/G). The panel states plus-strand
  alleles and the genome is plus strand, so no strand flipping is done at run time.
- `populations` holds only the codes `AFR, AMR, EAS, EUR, SAS`; free-text population labels
  from the research are resolved by the orchestrator before delivery.

## Done criteria

The feature is done when all of these hold:

1. The shipped `mcp_server/traits_panel.json` loads with `fatal is None`, `skipped == []` and
   `len(traits) >= 1` (asserted by a test, Loader test list).
2. `specs/fun-traits/panel-exclusions.md` exists, is non-empty, and lists MC1R red hair and ABO
   blood group as "needs a model (v2 candidate)" (asserted by a test in
   `tests/test_fun_traits.py` that reads the file and fails, not skips, if it is absent or empty).
3. The shipped-panel spot-check tests pass (hard-coded literals, three genotype classes covered
   per entry, no `(see rule)`).
4. All four no-row branches and the row-classification rules are covered by passing tests.
5. `GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v` and
   `GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py` are green.
6. This spec is copied to `specs/implemented/fun-traits.spec.md` and `specs/mcp.spec.md`
   section 8 is updated.

## Loader

`_load_panel() -> _Panel` in the discover section, reading the panel from a module-level
path constant `_PANEL_PATH = os.path.join(os.path.dirname(__file__), 'traits_panel.json')`
(`os` is already imported in `tools.py`; no `pathlib` import is added) (resolved
relative to the package, never the working directory), called lazily on the first `fun`
request and cached for the process (a module-level cache; tests reset it). It never
raises across the MCP boundary and never runs at import (a bad panel must not stop the
server or the other lenses).

`_Panel` holds `traits` (validated entries in file order, each with its file index),
`skipped` (list of `(id_or_index, reason)`), and `fatal` (a string or `None`).

1. File missing, unreadable, not JSON, wrong top-level shape (not an object, or `traits`
   not a list), `schema_version != 1`, `build != "GRCh37"`, or an **empty `traits` list**:
   `fatal` is set, `traits` is empty (an empty panel is a broken panel, not a valid one).
2. Otherwise each entry is validated independently against every rule above. An entry
   that fails is skipped whole (never partially loaded) and recorded in `skipped` with the
   **first failing rule in the fixed order below**. Duplicate `id`, `rsid` or `(chrom,pos)`:
   the first entry in file order wins, later ones are skipped (reason `duplicate_id`,
   `duplicate_rsid`, `duplicate_site`, checked last, in that order).
3. Any `fatal` or `skipped` content is logged once at ERROR level with the reasons.
   `tools.py` has no logger today, so the discover section adds, at its top (the
   top-of-file import block is untouched): `import logging` and
   `_panel_log = logging.getLogger('genoscope.panel')`.

**Validation order and reason tokens.** Per entry, checks run in this order and the
reason is the first token that fires: `not_object`, `unknown_key`, `missing_key`,
`bad_id`, `bad_title`, `bad_category`, `bad_gene`, `bad_snp`, `bad_outcomes`,
`bad_self_check`, `bad_grade`, `bad_basis`, `bad_pmids`, `bad_populations`,
`bad_caveats`, `bad_curator_note`, then the duplicate tokens. Within `bad_snp` the
sub-order is rsid, chrom, pos, ref, alt, strand and the reason is `bad_snp.<field>`
(likewise `bad_outcomes.<hom_ref|het|hom_alt>`). A missing id renders as `#<file_index>`.

Nested-object tokens (fixed, so the user-visible skipped note is deterministic):
- Unknown key inside the trait, `snp`, `outcomes`, an outcome object (`{label, sentence}`) or
  `evidence` is always the single token `unknown_key`, checked at the second position (before
  `bad_id`), never `bad_snp`/`bad_outcomes`/`bad_grade`.
- `missing_key` covers only a missing top-level trait key. A missing key inside a nested
  object uses the nested token: `bad_snp.<field>`, `bad_outcomes.<class>` (also when the
  outcome object lacks `label` or `sentence`, or is not an object), and for `evidence`
  `bad_grade` (missing `grade`), `bad_basis`, `bad_pmids`.
- `snp` not an object is `bad_snp.rsid` (first sub-check); `outcomes` not an object is
  `bad_outcomes.hom_ref` (first sub-check); `evidence` not an object is `bad_grade` (first
  evidence check). No `bad_evidence` token exists and none is added.
- `caveats` must be a non-empty list of strings, each non-empty after stripping, with **no
  length cap** (the longest candidate caveat is 261 chars); otherwise `bad_caveats`.

**Strictness.** Unknown keys: ignored at the top level, **rejected** inside a trait
(`unknown_key`, a typo such as `strnad` must not silently drop a rule) and inside `snp`,
`outcomes` and `evidence`. `pos` must be a JSON integer: a string, float (even `5.0`) or
bool is `bad_snp.pos`. `pmids` must be a list of **strings** of digits: integers are
`bad_pmids`. `schema_version` must be the integer `1` (not `true`, not `"1"`).

The loader rejects, at minimum (reason tokens as above): `ref` or `alt` not in `A/C/G/T` (including lower case,
multi-base, `N`, empty); `ref == alt`; `strand != "+"`; a `chr`-prefixed or non-autosomal
chrom; a grade other than A or B; an empty `pmids`; an outcome missing for any of the
three genotypes.

The shipped file must load with `fatal is None` and `skipped == []`; a test asserts it
(see Tests), so a bad commit to the panel fails CI instead of degrading production.

## Genotype determination

For each valid trait the lens determines the user's genotype class (`hom_ref`, `het`,
`hom_alt`) or "undetermined", at the trait's `(chrom, pos)`.

Query: one indexed statement per panel site (about 20 traits), never a multi-position
statement: `WHERE chrom IN (?, ?) AND pos = ?` with parameters `(c, 'chr' + c, pos)`, so
`chrom` is the leading predicate and the only index, `idx_variants_pos ON variants(chrom,
pos)`, is used (no scan of the 4.87M-row production table). Selecting
`rsid, chrom, pos, ref, alt, gt, filter` plus `dp, gq` when present (same
`_has_columns` guard as `_query_findings`). The genome rsID is **not** used to match
(rsIDs can differ; position is the key).

Each fetched row at the site is classified from `R = row.ref.upper()` and
`A = row.alt.upper()` (null or empty `alt` is `A = ''`). **Evaluation order is 5a, 1, 4, 2, 3,
5 (the numbers are identifiers, not the order); the first rule that applies wins.** Rule
5a is a pre-check: any `A` containing `,` (an unsplit multi-allelic ALT such as `GA,T`,
which `_gt_alleles` supports and test fixtures or non-normalised genome DBs can contain)
makes the trait undetermined (`unexpected_allele`), whatever else the row looks like, so a
`0/2` carrier of T is never read as reference. Rule 4 is
evaluated before rule 2 so `<NON_REF>` is not read as a substitution. The rules are
exhaustive: rule 5 is a catch-all, so every row at the site is either
ignored (rule 3) or matching (rule 4) or makes the trait undetermined (rules 1, 2, 5).

1. **Wrong reference (`ref_mismatch`).** The genome row's REF is the authoritative GRCh37
   plus-strand base. If `R` is a single base A/C/G/T different from `snp.ref`, or `R` is
   multi-base and its first base differs from `snp.ref`, the panel entry's ref/strand is
   wrong (or the build differs). The trait is undetermined (`ref_mismatch`), logged at
   ERROR with the trait id (`_panel_log`) **once per process per trait id** (a module-level
   set of already-logged ids, which tests reset together with the panel cache; genotype
   determination runs on every `fun` call, so per-call logging would flood), and no genotype is inferred from the panel.
2. **Changes or removes the SNP base (`unexpected_allele`).** Evaluated after rule 4
   (so only reached when rule 4 did not apply): `R`'s first base equals
   `snp.ref` and either `A == '*'` (spanning deletion: the base is deleted) or
   `len(R) > 1` and `A`'s first base differs from `R`'s first base (an MNV or
   substitution-bearing complex row), or `len(R) == 1` and `len(A) > 1` with `A`'s first
   base different from `R`. The trait is undetermined (`unexpected_allele`).
3. **Anchored indel: ignored.** `R`'s first base equals `snp.ref`, `A`'s first base
   equals `R`'s first base, and `len(R) > 1` or `len(A) > 1` (a deletion or insertion
   anchored at the site, for example ref `C`, alt `CA`). The row leaves the SNP base
   unchanged, never determines a genotype, and falls through to cases 2 and 3 below, so a
   trait that is really reference at the SNP is not reported as `unexpected_allele`.
4. **Matches.** `R == snp.ref` and either `A` is a single base A/C/G/T
   (case-insensitive), or `A` is a non-base placeholder ALT (`'.'`, `'<NON_REF>'`,
   `'<*>'`; a reference block or "no alternate" row). Evaluated second, right after
   rule 1 and before rule 2. For a placeholder-ALT row, case 1 below
   applies unchanged: `_gt_alleles` must give `(ref, ref)` (every GT index 0), which is a
   real `hom_ref` call; any non-zero GT index yields an allele outside `{snp.ref,
   snp.alt}` and so undetermined (`unexpected_allele`); a no-call GT is `no_call`.
5. **Catch-all (`unexpected_allele`).** Any row at the site not classified by rules 1-4,
   for example `R` a single non-ACGT character such as `N`, `R == snp.ref` with an ALT
   that is empty, null, or otherwise not a base, a placeholder or an anchored indel, or
   any other unrecognised shape. The trait is undetermined (`unexpected_allele`); a row
   at the site never falls through to the assumed or coverage-confirmed reference cases.

If any row at the site is classified 5a, 1, 2 or 5, the trait is undetermined with that reason
(`ref_mismatch` takes precedence over `unexpected_allele`) before cases below run.

Known limitation: a deletion anchored upstream whose span covers the SNP position is not
detected (its row sits at a different `pos`); the lens may then report a reference or
assumed-reference genotype at a site that is deleted on one or both haplotypes. Rows at
the site itself that delete or change the base are handled by rules 1 and 2 above.

Cases, in order:

1. **One or more matching rows.** For every matching row take `alleles = _gt_alleles(...)`.
   - Any row whose `alleles` is `None` (no-call) or not length 2: undetermined
     (`no_call`).
   - Any allele outside `{snp.ref, snp.alt}` (case-insensitive): undetermined
     (`unexpected_allele`); the lens never guesses which allele a third allele resembles.
   - Combination rule (ingest runs `bcftools norm -m -any`, annotate_vcf.sh:109, so a
     `0/0` row means "zero copies of THIS row's ALT", not "both alleles are reference").
     Split each matching row's pair into *non-reference rows* (the pair contains any allele
     other than `snp.ref`) and *all-reference rows* (pair is `(ref, ref)`). If at least
     one non-reference row exists, the all-reference matching rows are split siblings and
     never conflict; the non-reference rows must all give the same sorted allele pair,
     else undetermined (`conflicting_rows`), and the class and `call` come from the
     non-reference rows only. If every matching row is all-reference, the class is
     `hom_ref`. So `G>A 0/1` plus a sibling `G>T 0/0` or `G><NON_REF> 0/0` is a plain
     `het`, and `G>A 1/1` plus a `0/0` sibling is `hom_alt`; `conflicting_rows` arises only
     when two non-reference rows disagree (for example `G>A 0/1` and `G>A 1/1`).
   - Otherwise the class is `hom_ref`, `het` or `hom_alt` from that pair, the genotype
     is a real call, and `call` is built from the row (among the contributing rows, when
     several are identical, the one with the lowest `gq` then lowest `dp`, so the weakest evidence is reported). A
     null `gq` or `dp`, or a genome DB without those columns, sorts after any number
     (null is least preferred as "weakest"; a numeric value is chosen over null), and
     the final tiebreak is lowest `rowid`. The query carries an explicit `ORDER BY
     gq IS NULL, gq, dp IS NULL, dp, rowid` (the `gq`/`dp` terms are omitted when the
     columns are absent), and the first row is used, so output is deterministic.
2. **No matching row and `callable_regions` exists in the genome DB.** If a
   `status='callable'` interval covers the position, the class is `hom_ref`, assumed
   from the coverage track (caveat `confirmed_reference_by_coverage`, `call` null).
   Otherwise (low-coverage interval or no interval): undetermined (`no_coverage`).
   Implementation: check `_has_table(conn, 'callable_regions')`, then call
   `_callable_status(conn, [(c, pos), ('chr' + c, pos)])` (it does an exact `chrom=?`
   match per site, so the lens supplies both prefix forms) and map `homozygous_reference`
   to `hom_ref` confirmed, `no_coverage` or `None` (table present, no interval) to
   undetermined `no_coverage`. Interval semantics are `_callable_status`'s: 1-based
   inclusive. `_build_callable_lookup` is not used (it loads every interval into memory
   for a handful of sites). The stored chrom form of the covering interval is not
   reported by `_callable_status`; for `next` (below) the lens determines it with one
   extra `SELECT chrom FROM callable_regions WHERE chrom IN (?, ?) AND ? BETWEEN start
   AND end AND status='callable' LIMIT 1`.
3. **No matching row and no `callable_regions` table.** The genome holds variants only, so a
   missing row is read as reference only when the upload looks like a whole genome
   (`_looks_like_wgs`, below; evaluated once per call, not per trait):
   - whole-genome-like: the class is `hom_ref`, assumed, caveat
     `assumed_reference_no_coverage_track`, `call` null, **unless the plausibility guard
     below fires**.
   - otherwise (exome- or array-sized upload): undetermined with reason `not_wgs`. The
     trait is not returned and is counted in a note that says why (see lens step 4).

   When `callable_regions` exists it alone decides (case 2); `_looks_like_wgs` is not
   consulted and no assumption caveat is added.

   **Plausibility guard for an assumed reference (decisions D10).** A missing row has two
   explanations: a true reference genotype, or a variant call that was missed or filtered
   out. At some panel sites the GRCh37 reference allele is the rare one (ADH1B rs1229984:
   `T;T` is about 0% in EUR and `C;C` about 100%), so there a missing row is far more likely
   a missed call, and assuming reference would tell the user the rare outcome wrongly. Rule,
   applied only in case 3 (assumed, never for a real `0/0` row or a coverage-confirmed
   reference): look up the frequency of the `(ref;ref)` genotype in the resolved population
   with the same `pop_freq` lookup the `rarity` field uses. If a frequency is found and it is
   below `_ASSUMED_REF_MIN_FREQ = 0.02` (named module constant; chosen as about the order of a
   per-site missed-call rate in 30x short-read data), the trait is undetermined with reason
   `implausible_reference` and is not returned. If no frequency is available (no resolved
   population, no `pop_freq` table, or no row for that rsID, population and genotype) the
   assumption stands with its caveat. Measured on the production genome (EUR): 11 of the 18
   panel traits are assumed references; their `(ref;ref)` EUR frequencies range from 0.13 to
   1.0, two have no `pop_freq` rows (rs671, rs61729907), none is blocked by the guard, and the
   raw DeepVariant VCF holds no record at all at any of the 11 sites (no filtered-out call).

**`_looks_like_wgs(conn)`.** True iff both hold: (a) total variant rows >=
`_WGS_MIN_VARIANTS = 2_000_000` (named module constant), taken from the genome `meta` key
`total_variants` when the `meta` table exists (guard with `_has_table(conn, 'meta')`) and
the key holds a valid non-negative integer, else `count(*)` (an absent `meta` table, an
absent key and an invalid value all fall back to `count(*)`); (b) every
autosome `chr1`..`chr22` has at least one row (22 existence checks, each
`SELECT 1 FROM variants WHERE chrom IN (?, ?) LIMIT 1` with both prefix forms, relying on
the existing chrom index). Reasons: a typical exome VCF has tens of thousands of variants
and an array export well under a million, so the row threshold separates them by more than
an order of magnitude; the autosome check rejects a large but partial upload (for example
a few chromosomes). Measured on the production genome: 4,870,614 rows, `meta.total_variants`
present, no `callable_regions` table, so it is classed whole-genome. The rule is
deterministic, cheap and documented; it is a heuristic and the assumption stays flagged by
the caveat and the aggregate note.

Measured on the production genome (4,870,614 rows): `gt` is `0/1` 2,947,821, `1/1` 1,766,854,
`1/0` 85,672, `0/0` 70,267, and there are no haploid calls. `1/0` is treated exactly like `0/1`,
and `0/0` rows (left by multi-allelic splitting) are common, so their classification matters in
practice. Tests include a `1/0` row and a `0/0` row.

Haploid sites cannot occur (autosomes only). A row with `gt` `0/0` is a real hom-ref call when it is classified as matching (rule 4, including a placeholder ALT such as `.` or `<NON_REF>` on a reference-matching row); a `0/0` row classified by rule 1, 2 or 5 leaves the trait undetermined.

Genotype display: the sorted allele pair in the SNPedia form `(A;G)`, on the plus strand
(for an assumed reference, `(ref;ref)`).

## `fun` lens behaviour

`discover(lens='fun', ...)` (`_DISCOVER_LENSES` gains `"fun"` as the fifth value; the
invalid-lens error message lists it). `lens` is still case/space-normalised.

1. Population: `_discover_population(population, "fun")` as for the genotype lenses
   (caller value, else inferred, notes as today).
2. Load the panel. If `fatal`: return `DiscoverOut` with `total_matches=0`,
   `insights=[]` and the note `fun panel unavailable: {fatal}; the other lenses are
   unaffected`. Not an `ErrorOut`: the lens degrades and says so. If `skipped` is
   non-empty: add the note `{n} panel entries were skipped as malformed ({id}: {reason}, {id}: {reason});
   the rest are shown`: entries in file order, each `{id}: {reason}` (reason token as in
   the validation list, e.g. `bad_snp.pos`), joined by `, `; an entry without a usable id
   renders as `#<file_index>` (0-based position in the `traits` list), e.g. `#3:
   not_object`. The fatal strings are exactly:

   | cause (check order) | `{fatal}` |
   |---|---|
   | file missing | `traits_panel.json not found` |
   | file unreadable (OSError, or not valid UTF-8) | `traits_panel.json could not be read` |
   | not JSON | `traits_panel.json is not valid JSON` |
   | top level not an object, or `traits` not a list | `traits_panel.json has the wrong shape (expected an object with a traits list)` |
   | `schema_version != 1` | `unsupported schema_version (expected 1)` |
   | `build != "GRCh37"` | `unsupported build (expected GRCh37)` |
   | `traits` empty | `traits_panel.json has no traits` |

   The full note is then `fun panel unavailable: {fatal}; the other lenses are unaffected`.
3. Evidence filter: `min_evidence` keeps `grade <= bar` (A best) exactly as the other
   lenses; panel grades are only A or B, so `min_evidence='A'` withholds B traits and
   `B`, `C`, `D` withhold none. `withheld_below_evidence` counts withheld valid traits
   (before genotype determination, so it does not depend on the genome); the fun lens
   uses its own template, not `_withheld_note`: `{n} more candidates graded below
   {min_evidence} were withheld; pass min_evidence='B' to include them` (the panel holds
   only A and B), appended to `notes` only when `withheld > 0 and len(insights) < limit` (the existing
   condition at tools.py:2208, where `insights` is the returned page, not the eligible
   list). Tested against the exact string.
4. Determine genotypes for the kept traits. Undetermined traits are not returned as
   insights and are counted in one note:
   `{n} panel trait(s) could not be determined from this genome (no-call, conflicting
   calls, an unexpected allele, a reference base that disagrees with the panel, or no
   coverage at the site) and are not shown ({reason}: {k}, {reason}: {k})`. The parenthesis
   is appended after one space, with entries `reason: k` (token first, count second, a colon and
   one space between) joined by `, `, in the fixed order `no_call`, `unexpected_allele`,
   `ref_mismatch`, `conflicting_rows`, `no_coverage`, `not_wgs`, `implausible_reference`, omitting zero counts,
   e.g. `... are not shown (no_call: 1, not_wgs: 2)`. `{n}` is the sum. When the `not_wgs`
   count is nonzero, a **separate second note** is added after it: `{k} trait(s) were not
   determined because this upload does not look like a whole genome, so a missing variant
   row cannot be read as reference`. When the `implausible_reference` count is nonzero, a
   further separate note follows: `{k} trait(s) were not determined because the genome has no
   variant row at the site but the reference genotype is rare in {population} ancestry, so a
   missed call is more likely than a true reference genotype`.
5. Ancestry applicability (decided: show with caveat): when the resolved
   population is not in the trait's `populations`, the insight carries the caveat
   `outside_established_ancestry` and its `evidence.basis` is unchanged; when the
   population could not be resolved, caveat `ancestry_unknown`. The trait is never
   skipped for ancestry and nothing about its rank is hidden: it sorts after in-ancestry
   traits (see Ordering).
6. Note when any returned-eligible insight is an assumed reference (only possible when
   there is no `callable_regions` table and the upload looks like a whole genome): `N result(s) assume
   a homozygous-reference genotype because the genome has no variant at the site and
   no coverage track to confirm it (caveat assumed_reference_no_coverage_track)`. `N`
   counts all eligible insights, not just the page.
7. Empty result: if `total_matches == 0` and no note already explains it (no panel
   fatal, no undetermined, nothing withheld), add `no candidates for lens 'fun': the
   panel has no valid entries`.
8. Count invariant (tested): `total_matches + withheld_below_evidence + undetermined ==
   number of valid panel traits`.

**Note order in `notes` for the fun lens** (each only when it applies): notes from
`_discover_population`; the skipped-entries note; the undetermined note; the `not_wgs`
why-note; the `implausible_reference` why-note; the assumed-reference note; the withheld note; the empty-result note. (A panel
`fatal` returns its single note right after the population notes.) Exact-string and
determinism tests assert this order.

`min_evidence` null-grade degradation does not apply: panel grades never depend on
`snpedia.db` or `pubmed.sqlite`, so the lens works when those are absent (rarity and
corpus-linked `next` degrade, see below).

### Insight fields

For each eligible trait:

| field | value |
|---|---|
| `id` | `snp.rsid` (consistent with the `id` contract: rsID for genotype-like insights) |
| `kind` | `"trait"` |
| `source` | `"curated_panel"` |
| `title` | `f"{trait.title}: {outcome.label}"` |
| `why` | `f"A well-replicated {category_phrase} trait you can check against your own experience (curated evidence grade {grade})."` where `category_phrase` is a fixed map from `category` (`taste_food` -> `taste and food`, `senses` -> `senses`, `sleep` -> `sleep`, `sport` -> `sport`, `appearance` -> `appearance`, `metabolism` -> `metabolism`, `immunity` -> `immunity`) |
| `gene` | `trait.gene` or null |
| `genotype` | `(A;G)` plus-strand form |
| `direction`, `magnitude`, `percentile`, `raw_score` | null (a trait outcome is not good or bad) |
| `rarity` | `Rarity` from `pop_freq` for the panel `rsid` and the plus-strand genotype label in the resolved population, via the same phrase template as `_rarity_phrase`; null when no population, no `pop_freq` table, or no rows for the rsid in the resolved population ("rows for the rsid" always means rows with `population = <resolved population>`, as `_discover_rarity`, tools.py:1981, filters `WHERE population=?`; an rsid with EUR rows only yields null with no caveat when the population is AFR). When rows exist for the rsid in the resolved population but the genotype label has freq <= 0: null plus caveat `genotype_not_in_population_table` (as `_discover_rarity`). Lookup is by panel rsid (the panel rsid is curated; the genome rsid is not consulted) |
| `evidence.grade` | `trait.evidence.grade` |
| `evidence.basis` | `"curated panel entry, claim-level grade (not the paper-type proxy the other lenses use): " + trait.evidence.basis` |
| `evidence.pmids` | `trait.evidence.pmids` as curated, ordered as in the file (see note below) |
| `call` | `CallQuality(dp, gq, filter, low_confidence=_low_confidence(...))` for a real call; null for an assumed or coverage-confirmed reference |
| `caveats` | in this order: `trait.caveats`; then, as applicable, `low_confidence_call`, `assumed_reference_no_coverage_track` or `confirmed_reference_by_coverage`, `outside_established_ancestry` or `ancestry_unknown`, `genotype_not_in_population_table` |
| `clump_size` | 1 (panel sites are not clumped) |
| `next` | see "`next` strings" below |
| `outcome` (new) | `outcomes[class].sentence` |
| `self_check` (new) | `trait.self_check` |
| `category` (new) | `trait.category` |

**`next` strings.** Every emitted `next` string must resolve (parent spec, "Every emitted
`next` string must resolve", verification item 13). `query_variant(rsid=...)` raises
`NotFound` when the genome has no row and no `callable_regions` table, and falls back to
`snpedia.db` for rsID lookups, so the lens uses the position form:
- Real call: `query_variant(chrom='<chrom exactly as stored in the matched genome row>',
  pos=N)`.
- Assumed reference, no coverage track: **no** `query_variant` entry.
- Coverage-confirmed reference: `query_variant(chrom='<chrom in the prefix form stored in
  callable_regions>', pos=N)`.
- Then `search_literature(pmid='…')` for the first curated PMID that is in the local
  corpus and not retracted; omitted when none qualifies or `pubmed.sqlite` is absent.
`next` may therefore be empty for an assumed reference.

**`Evidence.pmids` convention.** Parent contract: in-corpus, non-retracted PMIDs. For the
panel, `pmids` holds the curated, verified PMIDs in file order, whether or not the corpus
contains them (a missing corpus must not hide a verified citation), **except** that a
PMID the local corpus marks retracted is **removed** from `pmids` and the insight gets the
caveat `curated_citation_retracted` (once, even if several are removed), so the field
never advertises a retracted paper, matching the parent contract. Corpus membership and
retraction are determined by a plain `articles` lookup by pmid (`SELECT pmid FROM
articles WHERE pmid IN (...)`) plus, only when the `retracted` column exists, its value;
`_pubmed_tier_map` is not used (it returns None when `evidence_tier`/`retracted` columns
are absent even though `articles` exists). When `retracted` is absent, nothing is treated
as retracted. When `pubmed.sqlite` or `articles` is absent, no `search_literature` is
emitted and nothing is removed. The schema comment on `Evidence.pmids` is updated to say
so. Decided here as the option consistent with the parent contract.

Caveat order addition: `curated_citation_retracted` follows `genotype_not_in_population_table`.

### Ordering and paging

Total order, deterministic, ascending: `(low_confidence_call, outside_or_unknown_ancestry,
grade_ord, file_index)`. Low-confidence calls sort last, as in every lens. An assumed
reference does not sort lower (otherwise reference-genotype answers, the common case,
would always trail). `total_matches` is the number of eligible insights before paging;
`offset`/`limit` slice the ordered list; `limit` is clamped to 1..25 and `offset` to >= 0
as today.

### Schema changes (additive)

In `mcp_server/schemas.py`, `Insight` gains three optional fields with defaults:
`outcome: str | None = None`, `self_check: str | None = None`,
`category: str | None = None`. Inline comments on `Insight.kind` / `source` add
`"trait"` and `"curated_panel"`. No other model changes; `DiscoverOut` is unchanged.

### Tool docstring

`discover`'s docstring gets the minimal mention: the `lens` list adds `fun (curated
checkable traits such as lactose or earwax type; each has a self_check question)`, and the
PROXY rule becomes "the evidence grade is a PROXY ... except lens 'fun', whose grade is
curated and claim-level". The "Use when" sentence, the examples and every other rule stay;
the normalised length must remain under 1500 characters (budget: about 400 characters
over today's 1093).

### Existing tests

Nothing in `tests/test_discover.py` needs to change. `test_validation_errors_list_valid_values`
(test_discover.py:831) loops over the four existing lens names with `assertIn` against
the error message, which still passes with a fifth value. The description test
(`test_tool_description_has_use_when_line_and_examples`) checks the opening sentence, three
examples, `< 1500` and the rule keywords `PROXY`, `base_rate`, `low_confidence_call`,
`clump_size`, `not medical advice`, `do not re-rank`; all must survive the docstring edit.
If implementation finds otherwise, name the exact assertion in the plan before editing it.

## Error handling and degradation summary

| condition | behaviour |
|---|---|
| panel file missing / malformed top level | empty result, note, ERROR log; other lenses unaffected |
| one entry malformed | that entry skipped, note, ERROR log |
| `snpedia.db` / `pop_freq` absent or population unresolved | `rarity` null, existing notes from `_discover_population` |
| `pubmed.sqlite` absent | no `search_literature` in `next`; grades unaffected |
| genome DB has no `dp`/`gq` | `call` fields null as elsewhere |
| trait undetermined | omitted, counted in the note |
| no variant row, no `callable_regions`, upload not whole-genome-like | trait undetermined (`not_wgs`), omitted, counted with a why-note |
| genome DB absent | the existing `NotFound` -> `ErrorOut` path (as other lenses) |

## Tests (`tests/test_fun_traits.py`)

Fixtures: the panel path is overridable for tests (a module-level path variable read by
`_load_panel`, not an env var, not a new config surface) so tests inject a temp panel and
reset the cache. Use two or three obviously synthetic entries (for example
`synthetic_taste`, placed at invented positions in the discover fixture world) plus
the **one real entry, rs4988235**, taken verbatim from the shipped panel so the test
also guards its encoding. Reuse the fixture builders
of `tests/test_discover.py` by import; do not edit that file. Its `_build_genome` creates
no `meta` table (production has `meta(key, value)`, webapp.py:228) and not all 22
autosomes, and the shared builder cannot be changed, so the WGS-like fixtures create the
`meta` table and row (`total_variants`) and insert at least one row on each of chr1..chr22
directly into the temp genome after `build_world`. Its `_exec_next` (test_discover.py:907)
has a dispatch table of only `query_findings`, `polygenic_scores` and `search_literature`
(`query_variant(...)` would raise `KeyError`), so `tests/test_fun_traits.py` defines its
own executor that also dispatches `query_variant`, and uses it for every `next` test. Each test states why it
matters (Rule 8).

Loader:
- Rejects, one test per rule: `ref` not ACGT; `alt` lower case; `ref == alt`;
  `strand` `"-"` or absent; `chr1`-prefixed chrom; chrom `X`; grade `C`; empty `pmids`;
  missing `het` outcome; duplicate `id`, `rsid`, `(chrom,pos)`. Each rejected entry is
  skipped while the valid ones still load.
- Missing file, invalid JSON, wrong `schema_version`, wrong `build`: `fatal` set.
- `specs/fun-traits/panel-exclusions.md` exists, is non-empty, lists MC1R red hair and ABO
  blood group as "needs a model (v2 candidate)" (the test fails, not skips, if the file is
  absent).
- Guard against accidental edits of the shipped data: no label, sentence, caveat or title
  contains `(see rule)`; hard-coded literal spot checks: the entry with `snp.rsid == 'rs4988235'` must be present (the
  test fails, never skips, if it is absent) with chrom `2`, pos 136608646, plus-strand ref `G`,
  alt `A`, strand `+`, `populations == ["EUR"]`, and its `hom_ref` sentence satisfies the substring rule in the Panel handoff bullet (case-insensitive: contains none of `none of the known`, `no known`, `any known`, `known lactase`; contains `rs4988235` or `this variant`); every entry's outcomes
  cover `hom_ref`, `het` and `hom_alt`; every entry's `populations` are within
  `AFR, AMR, EAS, EUR, SAS`. The spot checks do not read `panel.verified.json`.
- The shipped `mcp_server/traits_panel.json` loads with `fatal is None`,
  `skipped == []` and at least one trait, and every entry's `populations` and categories are in the allowed sets.

Genotype determination (each must fail if the branch is removed):
- Split siblings: het row `G>A 0/1` plus sibling `G>T 0/0` is `het`; same with
  `G><NON_REF> 0/0` sibling is `het`; `G>A 1/1` plus a `0/0` sibling is `hom_alt`; in each,
  `call` comes from the non-reference row. `G>A 0/1` plus `G>A 1/1` is `conflicting_rows`.
- Real het, hom-alt and hom-ref (`0/0`) rows produce the matching class and a
  `CallQuality`; low `dp`/`gq` yields `low_confidence_call` and sorts last.
- Row with a single-base `ref` different from `snp.ref` at the position (panel says G>A,
  genome row C>T het) is undetermined (`ref_mismatch`), logged at ERROR with the trait id
  exactly once across two identical calls (reset the logged-id set first; assert with
  `assertLogs` or a handler count), and is not reported as hom-ref; counted in the per-reason note.
- Row with multi-base `ref` whose first base equals `snp.ref` and whose alt first base
  equals it (anchored deletion) is ignored; with a first base different from `snp.ref`
  it is `ref_mismatch`.
- MNV row (ref `CA`, alt `TG`, `snp.ref` C) is undetermined (`unexpected_allele`).
- Row with alt `*` at the site is undetermined (`unexpected_allele`).
- Unsplit multi-allelic ALT (`snp.ref` G, ALT `GA,T`, gt `0/2`, and also `A,T` with `1/2`)
  is undetermined (`unexpected_allele`), never assumed or coverage-confirmed reference,
  even when `callable_regions` covers the site.
- Row `R == snp.ref`, alt `.`, gt `0/0` is a real `hom_ref` call (not assumed, no
  coverage caveat); same row with gt `0/1` is undetermined (`unexpected_allele`).
- Row `R == snp.ref`, alt `<NON_REF>`, gt `0/0` is a real `hom_ref` call, not
  `unexpected_allele`.
- Row with single-character non-ACGT `ref` (`N`) is undetermined (`unexpected_allele`),
  not assumed/coverage reference, even when `callable_regions` covers the site.
- Row `R == snp.ref` with empty string alt and with null alt: each undetermined
  (`unexpected_allele`), not assumed/coverage reference.
- Row `R == snp.ref` with an unrecognised single-character alt (`N`) is undetermined
  (`unexpected_allele`).
- Identical matching rows with null/missing `gq`/`dp` pick the numeric-evidence row, then
  lowest rowid, deterministically.
- Insertion anchored at the SNP (same single-base `ref`, multi-base `alt`, for example
  C to CA) is ignored, not `unexpected_allele`: with no other row the trait falls to the
  assumed/coverage reference case.
- No-call row, third allele, and two rows disagreeing are undetermined with the
  right per-reason count.
- The four no-row branches, each its own test: (1) `callable_regions` with a `callable`
  interval: confirmed `hom_ref`, no assumption caveat; (2) `callable_regions` with a
  low-coverage interval or no interval: undetermined (`no_coverage`), even though the
  upload is whole-genome-like; (3) no `callable_regions` and a whole-genome-like upload:
  assumed `hom_ref`, caveat `assumed_reference_no_coverage_track`, `call` null, aggregate
  note present; (4) no `callable_regions` and a small upload: undetermined (`not_wgs`), not
  returned, counted, with the why-note present.
- Plausibility guard (why: a missing row at a site whose reference genotype is rare is more
  likely a missed call, and assuming reference would assert the rare outcome): on a
  whole-genome-like fixture with no `callable_regions` and no row at the site, (a) `pop_freq`
  gives the `(ref;ref)` genotype a frequency below `_ASSUMED_REF_MIN_FREQ` in the resolved
  population: undetermined `implausible_reference`, not returned, counted in the undetermined
  note, its why-note present with the population code, count invariant holds; (b) frequency
  at or above the constant: assumed `hom_ref` as in branch 3; (c) no `pop_freq` row for the
  rsID, or no resolved population: assumed `hom_ref` as in branch 3; (d) the guard does not
  apply to a real `0/0` row or to a coverage-confirmed reference even when the frequency is
  below the constant.
- `_looks_like_wgs`: with no `meta` table at all (the unmodified fixture genome) it falls
  back to `count(*)` without error; false below `_WGS_MIN_VARIANTS` (patch the constant or `meta` value in
  the fixture rather than building 2M rows); false when `>=` threshold but one autosome is
  missing; true with `meta.total_variants` at threshold and all 22 autosomes; `count(*)`
  fallback used when `meta.total_variants` is absent or invalid; both `chr`-prefixed and
  unprefixed storage.
- Fixtures cover a trait whose notable outcome is `alt/alt` and one whose notable outcome
  is `ref/ref` (at several real sites the GRCh37 reference allele is the trait allele, for
  example ADH1B rs1229984, ACTN3 rs1815739, SLC24A5 rs1426654, so most people have a
  homozygous-alt row); and at least one palindromic (A/T or C/G) site, asserting the
  plus-strand alleles are used as-is with no strand flipping.
- Genome chrom with and without `chr` prefix both resolve.
- The rsID stored in the genome differs from the panel rsID, same position: still
  determined (position is the key).
- Strand/direction guard (not reading expectations from the panel file): the required real
  entry is rs4988235. The test hard-codes chrom `2`, pos 136608646, ref `G`, alt `A` and
  asserts the shipped entry equals them (failing, not skipping, if the entry is absent). It
  runs lens output for a synthetic genome in each class and asserts, on the insight `title`
  plus `outcome` text, case-insensitively: `(G;G)` (`hom_ref`) contains `non-persistent`;
  `(A;G)` (`het`) and `(A;A)` (`hom_alt`) contain `persistent` and do not contain
  `non-persistent`. The orchestrator's delivered `label` for these classes must therefore
  satisfy those exact substrings (for example `Lactase non-persistent` and `Lactase
  persistent`). An inverted entry must fail it.

Lens and envelope:
- `lens='fun'` is accepted case-insensitively; an invalid lens message lists `fun`.
- Insight field contract: `kind='trait'`, `source='curated_panel'`, `id` = panel rsid,
  `title`, `why`, `evidence.basis` begins with the claim-level prefix, `evidence.pmids`
  equals the curated list, `outcome`, `self_check`, `category`, `direction` null.
- Rarity present from `pop_freq` for an assumed hom-ref (the reference genotype label is
  looked up), null when the rsid has no rows in the resolved population (including rows only for another
  population, for example EUR rows with population AFR: null, no caveat),
  `genotype_not_in_population_table` when freq is 0.
- `next`: real call has `query_variant(chrom=<stored form>, pos=N)`; assumed reference
  has none; coverage-confirmed reference uses the `callable_regions` prefix form;
  `search_literature` only for a non-retracted PMID in the fixture corpus, none with
  `pubmed` absent. Every emitted `next` string in each of the three cases (real, assumed,
  confirmed) is parsed and executed and asserts no `ErrorOut`, including a real call whose
  genome rsID differs from the panel rsID with `snpedia.db` absent.
- Retraction: a curated PMID marked retracted is absent from `evidence.pmids`, never in
  `next`, and the insight has `curated_citation_retracted`; with an `articles` table
  lacking `evidence_tier`/`retracted` columns, in-corpus PMIDs still work and nothing is
  removed.
- Withheld note for `fun` equals exactly the `min_evidence='B'` template string.
- Loader strictness: unknown key in a trait rejected (`unknown_key`), unknown top-level
  key ignored; `pos` as string/float/bool and `pmids` as integers rejected; empty
  `traits` is `fatal`; an entry failing two rules reports the earlier one in the fixed
  order; two runs give identical `skipped` text; the panel path resolves independent of
  the working directory (chdir to a temp dir, shipped panel still loads).
- Ancestry: population outside `populations` yields `outside_established_ancestry` and
  sorts after an in-ancestry trait; unresolved population yields `ancestry_unknown`;
  neither skips the trait.
- `min_evidence='A'` withholds a B trait and counts it; the count invariant
  `total_matches + withheld + undetermined == valid traits` holds across all scenarios.
- Paging: `limit=1` pages cover the same list as `limit=25`; `offset` beyond the end
  returns empty with no spurious "no candidates" note; `limit`/`offset` clamping.
- Deterministic: two identical calls return identical output.
- Panel `fatal`: result is empty with the note, `isinstance(out, DiscoverOut)`, and
  `discover(lens='good_news')` still works in the same world.
- Other lenses unaffected: for `surprising`, `good_news`, `risks` and
  `polygenic_extremes` on the fixture world, no insight has `kind == 'trait'` or
  `source == 'curated_panel'`, and `outcome`, `self_check`, `category` are None on every
  insight. With the panel path pointed at a missing file, those lenses' output and notes
  are identical to a run with a valid panel (the loader is not invoked, no panel note).
- Docstring: still under 1500 characters after normalisation and contains `fun`.

Run: `GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v` (baseline 255 OK)
and `GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py` (6/6) stay green.

## Observability

No new telemetry. `usage.record` already reads `total_matches` and the list field
generically, and `lens` is already an input it records.

## Open questions

None. Decided (see `decisions.md`): panel sites with no variant row are read as reference
only on whole-genome-like uploads when no coverage track exists (D1); out-of-ancestry
traits are shown with a caveat (D2); `fun` is a lens only (D3); v1 is single-SNP only (D4);
the shipped panel comes from the verified file and is delivered finished, with no converter
(D5, D7); row classification is exhaustive and the done criteria are an explicit list (D6);
alcohol-flush traits may ship with a brief caveat (D8); `1/0` is treated like `0/1` (D9).
