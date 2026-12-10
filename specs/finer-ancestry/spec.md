# Spec: Finer ancestry (`lineage().finer_ancestry`, stream S4b)

Status: **draft.** Inputs: `brief.md`, `decisions.md` (D1-D11, binding), `research.md`,
`results.json`, `prototype_panel.py`, `study.py`, `literature-addendum.md` in this
directory. Plan: `specs/plans/insight-surface-v2.plan.md` (S4b). Conventions: `CLAUDE.md`
(Rules 2, 3, 7, 8, 10, 11 drive most choices below).

## 1. Goal

`lineage()` has a `finer_ancestry` section that says `available: false`. Make it say
something finer than the continent, honestly: the genome's closest of 13 groups of
1000 Genomes reference samples, with a tempered confidence, the top three nearest
reference populations, a refusal when the evidence does not single out a group, a flag
when the genome looks between or outside the reference groups, and in-text sentences that
state what the reference set does not contain. The measured basis is the study in
`results.json`: 13 groups, 97.6% top-1 on 2,504 held-out samples, every group at least
93.0%, from 20,000 markers, 0.81 s end-to-end, 3.92 MB file. The same study measured the
limit that decides the wording: a population absent from the reference is named its
nearest neighbour, confidently, and never flagged (held-out Japanese called Han Chinese
in Beijing 101 times of 104, flagged 0 times).

## 2. Non-goals

- Local ancestry, chromosome painting, admixture proportions, any percentage by region or
  country. The output has no such field and a test walks it for `%`/`percent` (section 9).
- Any 26-population headline or per-population accuracy statement (D6). Not a finer split
  of the American group (D1/D5).
- A new dependency. numpy is already in `requirements.txt` but is imported only by the
  offline builder and study, never by the runtime scorer (the study measured pure-Python
  total 0.17 s at 20,000 markers, so numpy does not matter at query time).
- Server `INSTRUCTIONS`, `mcp_server/prompts.py`, `skills/` (stream S8).
- Running the genome-wide build in this batch (D7), or committing a data file built from
  the study's five chromosomes.
- Re-pointing `infer_ancestry` (section 8: decided against, named follow-up).

## 3. Dependency on S4

`mcp_server/lineage.py` does not exist in this worktree; it is stream S4. This spec
delivers `mcp_server/finer_ancestry.py`, which exposes
`finer_ancestry_section(genome_conn) -> FinerAncestry` and the `FinerAncestry` model.
S4's `lineage()` embeds the model unchanged as its `finer_ancestry` field and calls the
function inside its existing `asyncio.to_thread` worker. Assumption: S4's placeholder for
this field is `available: false` plus a reason; this spec replaces it. All tests here
exercise `finer_ancestry_section` directly and need nothing from S4.

## 4. Data file: `data/finer_ancestry.db`

Path via `config.finer_ancestry_db_path()` in `mcp_server/config.py`: `$FINER_ANCESTRY_DB`,
else `data/finer_ancestry.db`, same shape and docstring style as `clinvar_db_path()`.
Optional like the other catalogs. Opened read-only via sqlite URI `mode=ro`.

Tables (all written in one transaction; strings are plain text, no blobs):

| table | columns | notes |
|---|---|---|
| `meta` | `key TEXT PRIMARY KEY, value TEXT` | see below |
| `populations` | `ord INTEGER PRIMARY KEY, pop TEXT, superpop TEXT, n_samples INTEGER, description TEXT` | `description` is the 1000 Genomes project's own sampling description, verbatim (research 8.1.2, 9.3) |
| `groups` | `group_id TEXT PRIMARY KEY, label TEXT, members TEXT` | `group_id` is `"+".join(sorted(members))`; `members` is JSON; `label` follows research 8.3 |
| `group_accuracy` | `group_id, n INTEGER, top1 REAL, ci_lo REAL, ci_hi REAL` | from `results.json` `candidate_partitions.refined13.per_group` |
| `reference_gap_test` | `population, n, nearest_called, nearest_called_n, flagged_fraction, median_posterior` | the held-out-Japanese row, from `results.json` `leave_one_pop_out.JPT` |
| `markers` | `id INTEGER PRIMARY KEY, chrom INTEGER, pos INTEGER, ref TEXT, alt TEXT, freqs TEXT` | `freqs` is a JSON list of ALT frequencies in `populations.ord` order, rounded to 4 places and Laplace-smoothed so none is 0 or 1; index `idx_markers_pos ON markers(chrom, pos)` |

`meta` keys, all required (reader returns `available: false` naming the first missing
key): `schema_version`, `release` (`1000 Genomes phase 3, 20130502`), `assembly`
(`GRCh37`), `source_urls` (JSON: genotype VCF directory, strict mask, sample panel file),
`build_date` (UTC date), `n_markers`, `n_reference_samples`, `chroms` (comma list of
autosomes used), `partition` (`refined13`), `temper`, `group_threshold`,
`admix_margin_threshold`, `mix_topn`, `min_usable_fraction`, `maf_min`, `r2_max`,
`ld_regions_excluded` (`price2008` or `none`, plus a reason when `none`),
`overall_accuracy`, `overall_ci_lo`, `overall_ci_hi`, `results_sha256`,
`study_n_folds`.

Markers are keyed `(chrom, pos, ref, alt)` on GRCh37, bare chrom numbers 1-22, never rsID
(research 7.1). Autosomal SNVs only; no sex chromosomes or chrM (research 6.9).

## 5. Builder: `build_finer_ancestry.py` (repo root)

Style of `build_pop_freq.py`: argparse, idempotent, prints what it did, non-zero exit on
any failure, no silent skips (Rule 11). Stages, promoted from `prototype_panel.py`
(`extract`, `build`; same MAF 0.05, LD window 100/step 50, r2 < 0.1, spacing thinning,
informativeness ranking, Laplace smoothing 1.0; no second method is invented):

1. `extract` per autosome (bcftools + tabix on PATH; an external tool, not a Python
   dependency): VCF to dosage/haplotype matrices, deleting each VCF before the next.
2. `build`: pool, MAF filter, LD prune, select `--markers` (default 20000, D3).
3. `measure`: run the held-out study on that same extracted data and write `results.json`.
   `specs/finer-ancestry/study.py` is promoted to `finer_ancestry_study.py` (repo root),
   parameterised on chromosomes and work directory instead of its `CHROMS` env default of
   20,21,22. Its logic is not changed. This stage produces `temper`
   (`calibration_tempered.T_mean`), `admix_margin_threshold`
   (`admix_threshold_per_marker`), the per-group accuracy and the Japanese row.
4. `write`: the db of section 4. `group_threshold` is the constant 0.60 (D4), not measured
   by the study but recorded.

Rules:

- **No hand-typed calibration or accuracy numbers.** `DEFAULT_CONFIG`'s literal `temper`,
  `admix_margin_threshold` and any accuracy figure are not carried over; the group
  partition and labels are (they are a decision, D1). A test greps the builder and
  `finer_ancestry.py` for numeric literals in those roles.
- **Refuse a mismatched `results.json`.** The writer exits non-zero unless
  `results.meta.chroms` equals the chromosomes in the db, `ship_partition == "refined13"`,
  the study's partition equals the configured groups, and the study measured the same
  marker count being written. The db records `results_sha256`.
- **Genome-wide gate (D7).** Without `--allow-partial`, the CLI refuses to write unless all
  22 autosomes are present. With `--allow-partial` it writes, and the reader emits the
  five-chromosome caveat (section 7.4). The library function `write_panel_db()` used by
  tests has no gate.
- **Deterministic.** Fixed seed (the study's 20130502), sorted marker order, no wall-clock
  except `build_date`. Two builds of the same inputs give identical `markers`, `groups`
  and `meta` (except `build_date`).
- **Atomic replace.** Write `data/finer_ancestry.db.tmp`, fsync, `os.replace`; on any
  failure the old file is untouched and the temp file removed.
- **Long-range LD (D10).** Regions are read from a file passed as `--ld-regions`, which
  the implementer transcribes from Table 1 of Price et al. 2008 (AJHG, PMID 18606306) in
  the paper itself, not the Genome Analysis Wiki copy. Markers inside are dropped before
  LD pruning. If the primary table cannot be obtained the build runs without the flag,
  stores `ld_regions_excluded=none` with the reason, and `FINER_ANCESTRY_DATA.md` and the
  caveats say so. The measured effect of not excluding them is not yet known and must be
  stated as unmeasured, not guessed, until the study is re-run both ways.
- **Provenance** shown to users: release, assembly, marker count, reference sample count,
  chromosomes, build date, overall and per-group accuracy, source URLs.

## 6. Query side: `mcp_server/finer_ancestry.py`

Pure Python and sqlite3; no numpy. The panel is read once per `catalog_sig(path)` and
cached in process (rebuilt file invalidates, as `catalog_sig` is documented to do).

### 6.1 Scoring

`score()` from `prototype_panel.py` is the query-side implementation: per-population
binomial log-likelihood over ALT copies (frequencies clamped to `[1e-9, 1-1e-9]`), tempered
softmax with `temper` from `meta` (D4: always applied, no switch, the raw posterior is
never returned or logged), group posterior as the sum of population posteriors in the
group, best equal two-population mixture among the `mix_topn` (6) best single populations,
and `margin = (best_mix - best_single) / n_markers_scored`.

Marker reading follows `read_genome`: for each panel marker look up `variants` by
`chrom IN (bare, 'chr'+bare) AND pos = ?` through `idx_variants_pos`, in chunks that keep
bound variables at or below 900. Per marker:

- no row: 0 ALT copies (genoscope stores only non-reference rows);
- a row with the panel's `(ref, alt)` and a complete genotype: its ALT copy count;
- a no-call genotype, or rows at the position none of which is the panel's pair: the
  marker is **missed** (excluded from the likelihood and from `n_markers_scored`), never
  read as 0 (research 6.6).

### 6.2 Outcome rules (evaluated in this order)

1. **Unavailable** (`available: false`, `reason` set, no other claim, research 8.2 last
   bullet): db missing or unreadable, a `meta` key missing, `schema_version` unknown, genome
   not available, genome not whole-genome-like (`tools._looks_like_wgs` false, because
   "no row means reference" is only true for whole-genome data), or
   `markers_used / n_markers < min_usable_fraction` (0.80, see OPEN QUESTION 2). The reason
   text names which. A failure here changes nothing else in `lineage()` (brief 1).
2. **Between or outside** (`status = "between_or_outside_reference"`): `margin >
   admix_margin_threshold`. No group, no confidence and no population list is returned
   (research 8.1.5: the single-population answer for an admixed genome is actively
   misleading, e.g. a CEU x YRI F1 is called ASW 99 of 99); `closest_mixture` names the two
   populations, and the flag field is true.
3. **Not placed** (`status = "not_placed"`): highest group posterior below 0.60
   (`group_threshold`, D4). Reason sentence: "Not reported: the evidence does not single
   out one reference group." No group, no population list.
4. **Placed** (`status = "placed"`): group, tempered group posterior (3 places), the top
   three populations by tempered posterior with 3-place scores, each with its verbatim
   1000 Genomes description, the group's held-out accuracy and CI from `group_accuracy`,
   the overall accuracy from `meta`.

Decision recorded here, not left open: when the flag fires the group is withheld even
though the flag false-alarms on 5.0% of unadmixed reference samples by construction and
13.1% of all 2,504 (`admix_false_alarm`). Reporting a group beside the flag was rejected
because the study shows the confident single answer is the harm for admixed genomes.

### 6.3 Output model

`FinerAncestry(BaseModel)`, defined in `finer_ancestry.py`:

```
available: bool
reason: str | None
status: "placed" | "between_or_outside_reference" | "not_placed" | None
group: str | None                    # group_id, e.g. "CEU+GBR"
group_label: str | None              # "the reference samples collected in ..."
confidence: float | None             # tempered group posterior
nearest_populations: list[{population, description, score}]   # at most 3, placed only
between_or_outside_reference_groups: bool
closest_mixture: list[str] | None    # two population codes, flagged only
markers_in_panel: int
markers_used: int
markers_missed: int
accuracy: {group_top1, group_ci, overall_top1, overall_ci, n_group} | None   # placed only
statements: list[str]                # mandatory sentences, in order, user-visible
caveats: list[str]                   # D11
provenance: {release, assembly, build_date, n_markers, n_reference_samples, chroms, ld_regions_excluded, source_urls}
```

No field for a country, ethnicity, nationality, region percentage, or origin date/place.
No raw (untempered) posterior and no per-population accuracy anywhere.

## 7. Wording (D2, D6, D11)

All sentences are template constants in `finer_ancestry.py` with placeholders; every number
in them is filled from the db (`group_accuracy`, `meta`, `reference_gap_test`), never typed
in. Group labels always take the form "the reference samples collected ...", never a bare
demonym or nationality (research 8.2, 8.3).

### 7.1 Mandatory in `statements` on every response with `available: true`

- **(a) Similarity, not identity.** "This is genetic similarity to a reference set: this
  genome is closest to the 1000 Genomes reference samples from {label}. It is not a
  statement about nationality, ethnicity, or where anyone's family is from." The first
  sentence is adapted for `between_or_outside_reference` and `not_placed` (it then names no
  group).
- **(b) What the reference set lacks.** Names the Middle East, Central Asia, Oceania, North
  and East Africa, eastern Europe, and Scandinavia outside Finland; says someone whose
  ancestry lies there is reported as the nearest group that does exist, with a
  confident-looking score; and quotes the measured case: "In a test, a held-out Japanese
  genome was called Han Chinese in Beijing {nearest_called_n} times out of {n}, and was
  never flagged." Placeholders come from `reference_gap_test`. If that table has no row,
  the reader returns `available: false` (the sentence is a condition of shipping, D2).
- **(c) Where the accuracy applies.** "The accuracy figure applies to people the reference
  set represents; it says nothing about people it does not." Placed responses append the
  figure: "In a held-out test on all {n_reference_samples} reference samples, this group
  was called correctly {group_top1} of the time (95% CI {lo}-{hi}); across all
  {n_groups} groups, {overall_top1}."

### 7.2 Additional mandatory sentences

- **Cannot separate** (placed responses, groups with more than one member): generated from
  the group's `members` and their descriptions: "In the reference data these cannot be
  told apart at any marker count: {members}." Singleton groups omit it.
- **Americas** (placed, group `CLM+MXL+PEL+PUR`): "The 1000 Genomes reference samples from
  the Americas are themselves recently admixed, so a match to them means the genome
  resembles that mixture, not a single ancestral source." This group is reported, never
  suppressed or split (D5).
- **Between or outside** (flagged): "This genome fits a mixture of two reference groups
  better than any single one (closest: {X} and {Y}). A single closest group is not
  reported."

### 7.3 Caveats (D11), always present, in `caveats`

1. The marker pool came from {n_chroms} chromosomes. Emitted only while `chroms` has fewer
   than 22 autosomes; absent after a genome-wide rebuild.
2. The grouping was partly derived from the same reference data it is scored on, so the
   accuracy is somewhat optimistic.
3. Confidence intervals ignore variance from fold assignment and marker selection, so they
   are narrower than the true uncertainty.
4. Relatedness among reference samples was not checked.
5. If `ld_regions_excluded = none`: the long-range LD regions were not excluded.
6. The markers were chosen with a 0.80 usable-marker floor that was not measured against
   clustered missing data (see OPEN QUESTION 2).

### 7.4 Forbidden content

Test (section 9) walks the full serialised output for: `%`, `percent`, any bare demonym or
nationality from a fixed list (Finnish, Tuscan, British, Japanese outside the quoted
sentence (b), Chinese outside the quoted sentence (b) and the verbatim descriptions, and so on), "ancestors", "origin",
"you are", "your ancestry is", and any number that is not a count, a tempered score, or a
db-sourced accuracy.

## 8. `infer_ancestry` is not re-pointed (D9)

Decision: leave it, name the follow-up. The brief allows re-pointing only if schema and
callers are unchanged. The schema could be preserved (sum the 26 population posteriors into
five superpopulations; `AncestryOut` fields are unchanged), but it fails the other tests:

- The calibration is of the 13-group posterior (`calibration_groups_tempered`). A
  five-superpopulation sum has no measured calibration in `results.json`, so a `confidence`
  there would be an unvalidated number presented as measured (D4, Rule 11).
- The new panel exists only after a genome-wide build (D7); until then `infer_ancestry`
  would need both code paths, and `query_findings`, `discover`, `polygenic_scores` and
  `genome_summary` consume its output and have tests pinned to its current values and
  `markers_used` scale.
- The tempered posterior has no counterpart for the five-group `note` text it carries.

Follow-up (named, not built here): measure a five-superpopulation calibration with the
same study, then swap `_infer_ancestry`'s frequency source, in its own stream. Measured
motivation: the panel's five-group accuracy is 99.1% against the SNPedia path's HapMap
single-cohort frequencies.

## 9. Performance, size, observability

- End-to-end `finer_ancestry_section` on a whole-genome DB under 2 s; measured basis 0.81 s
  in the study, 0.17 s of it scoring. A test with a 20,000-marker synthetic panel asserts
  under 2 s on the CI box.
- Serialised `FinerAncestry` at most 6,000 chars in every outcome
  (`len(out.model_dump_json()) <= 6000`), and lineage's full output asserted against
  `config.max_response_chars()` (default 50,000) by S4. The section sits inside the
  response cap measured by `cap()`; it is not itself list-shaped, so it does not shed.
- Logging: at most one `genoscope.finer_ancestry` info line per call: outcome, markers
  used/missed, elapsed ms. Never genotype values or the genome path.
- File size: 20,000 markers is about 3.9 MB (research 5.10); the Dockerfile copies
  `data/finer_ancestry.db` like the other catalogs once it exists.

## 10. Documentation deliverables

- `mcp_server/FINER_ANCESTRY_DATA.md` (style of `PGX_DATA.md`): sources and URLs, release,
  licence and attribution text from research section 9 (1000 Genomes phase 3 genotypes,
  strict mask, population descriptions), what the db holds, how it is built and where it
  must run (not on Fly; about 20 GB free, 14.4 GiB download, 4-6 hours), and the per-group
  accuracy table **generated** from the db / `results.json` by a small script, not typed.
  Until the genome-wide build exists the file states that no data file ships and the
  section reports unavailable.
- `specs/mcp.spec.md`: in section 8 (Tools) the `lineage` entry gains the `finer_ancestry`
  section contract (section 6.3 here); section 5 layout lists `finer_ancestry.py`,
  `build_finer_ancestry.py`, `finer_ancestry_study.py`, `FINER_ANCESTRY_DATA.md`; section
  14 (Configuration) lists `FINER_ANCESTRY_DB`. No change to section 10 (S8).

## 11. Tests (hermetic: `tests/test_finer_ancestry.py`)

No network, no bcftools, no 1000 Genomes data. A small panel (for example 4 populations in
3 groups, a few hundred synthetic markers, a synthetic `results.json` with sentinel values
such as accuracy 0.8765) is written by `write_panel_db()`; genomes are built with the same
in-test sqlite construction as `tests/test_pharmacogenomics.py`. Each test names the
behaviour it protects (Rule 8).

1. Missing, unreadable, wrong-schema db, or a missing `meta` key: `available: false` with
   a reason naming it; `lineage`-side fields untouched.
2. Non-whole-genome DB: unavailable (an array-style genome must not be scored as reference
   homozygous everywhere).
3. Placed: a genome sampled from one synthetic group returns that group, confidence equal to
   the tempered group posterior, three populations in score order.
4. Tempering is always applied: with a panel whose raw posterior would exceed 0.99, the
   returned confidence equals the tempered value; no raw posterior appears in the output.
5. Abstention: a genome equidistant between two groups returns `not_placed` with the
   reason sentence and no group or populations; threshold read from `meta`.
6. Between/outside: an exactly 50/50 synthetic mixture of two groups returns the flag,
   `closest_mixture` of the two, no group.
7. Missing-marker rule: a no-call or wrong-allele row marks the marker missed and not 0;
   no row scores 0; usable fraction below 0.80 returns unavailable; counts add up
   (`used + missed == in_panel`).
8. Mandatory wording: for placed, flagged and not-placed outcomes, sentences (a), (b), (c)
   are in `statements` (not only `caveats`); the sentence (b) region list and the
   Japanese figure come from the db (sentinel values appear); a db without
   `reference_gap_test` returns unavailable.
9. Cannot-separate sentence: present with the right members for a multi-member group,
   absent for a singleton. Americas sentence present for `CLM+MXL+PEL+PUR` only.
10. Numbers come from the db: change the sentinel accuracy in a rebuilt db and the output
    changes with it; a static check finds no accuracy or calibration literal in
    `finer_ancestry.py` or `build_finer_ancestry.py`.
11. Forbidden content walk (section 7.4) over every outcome.
12. Size and speed: section JSON at most 6,000 chars in every outcome; 20,000-marker
    synthetic panel under 2 s.
13. Builder: `write_panel_db` is deterministic (two builds, equal tables); atomic replace
    leaves the old file intact when a write fails midway; the CLI refuses fewer than 22
    autosomes without `--allow-partial`; refuses a `results.json` whose chromosomes, marker
    count or partition differ; stores `results_sha256`; the five-chromosome caveat appears
    exactly when `chroms` has fewer than 22.
14. Scorer parity: on a fixture frequency table the query-side `score` returns the same
    group, confidence and flag as the prototype `score` run on the same panel.

## 12. Open questions

- **OPEN QUESTION 1: where may the genome-wide build run?** (D7.) It needs a machine with
  about 20 GB free, a 14.4 GiB download, 4-6 hours, and bcftools/tabix; it cannot run on
  Fly. Options: (a) a developer machine or CI box the owner names, build once and commit
  or deploy `data/finer_ancestry.db` like `snpedia.db`; (b) a scheduled CI job that
  rebuilds on each 1000 Genomes or spec change (reproducible, but costs a 14 GiB download
  per run). Until answered the section ships `available: false`.
- **OPEN QUESTION 2: the 0.80 usable-marker floor.** Research 6.6 calls it a guess; the
  only evidence is the random-dropout curve (97.4% at 10% missing). Clustered dropout, the
  realistic case for a low-coverage region, was not measured. Options: (a) ship 0.80 and
  disclose it (caveat 6, as drafted); (b) add a clustered-dropout experiment to the study
  before the genome-wide build and set the floor from it (costs extra study work in the
  4-6 hour build); (c) a stricter floor such as 0.90, which refuses more real genomes with
  no measurement behind it either.
