# Decisions: summary-hooks (binding)

Decided by the user on 2026-12-10 unless marked "orchestrator". These close the spec's
open questions; the spec must be written for the decided option only.

## D1. `Finding.content` is replaced with plain text (user)

For SNPedia and genoset findings `content` becomes cleaned plain text. No second field,
no `content_format` parameter.

## D2. Template handling: keep data-bearing boxes as compact lines (user)

The user chose: "Data-bearing boxes (ClinVar significance, GWAS trait / p-value / odds
ratio, OMIM) would be kept as compact lines; chip lists and infoboxes dropped."

Template inventory, measured read-only on the production `snpedia.db` on 2026-12-10
(261,074 `Rs…` pages; 34 distinct template names; only 19 pages contain a wiki table).
Pages using each template, and the argument names seen:

| Template | Pages | Handling |
|---|---|---|
| `Rsnum` | 102,880 | drop (infobox; data in structured fields) |
| `Genotype` | 99,086 | drop (allele1/allele2/magnitude/repute/summary are structured fields) |
| `on chip` | 74,768 (334,246 uses) | drop |
| `ClinVar` | 67,272 | keep one line: significance, condition, review status, accession, and the allele it applies to. Args: `CLNSIG`, `CLNDBN` / `Disease`, `CLNREVSTAT`, `CLNACC`, `REF`, `ALT`, `FwdREF`, `FwdALT`, `Reversed`; drop the rest (`VP`, `SSR`, `SAO`, `WGT`, `GENEINFO`, `CLNDSDB…`, `CAF`, …) |
| `population diversity` | 28,219 | drop (data via `population=`) |
| `PMID Auto` | 25,175 (71,865 uses) | keep as `PMID <n>: <Title>` |
| `PMID Auto GWAS` | 12,927 | keep one line: `PMID`, `Trait`, `Pval`, `OR` (omit when `None`/empty), `RiskAllele` |
| `omim` | 12,733 | keep as `OMIM <id>[: <desc>]` (`desc` present on about 18%) |
| `PMID` | 5,989 | `PMID <n>` inline |
| `GWAS Summary` | 392 | keep one line: `PubMedID`, `Condition`, `Risk Allele`, `pValue`, `OR`, `95CI` |
| `Report GE` | 104 | keep one line: `PubMed`, `Disease`, `RiskAllele`, `OddsRatioAll`, `RiskPopulation` |
| `doi` | 339 | `doi:<value>` inline |
| `haplogroup`, `hgsnp`, `haplogroup snp` | 290 / 201 / 385 | keep one line from `hgsnp` (`derived_haplogroup`, `ancestral_allele`, `derived_allele`) and `haplogroup|X` as `haplogroup X`; drop the bare marker |
| `Include|ClinGen Actionability X`, `:ClinGen Actionability X` (transclusions) | about 11,700 | keep as `ClinGen actionability list: X` |
| everything else (`snp near feature`, `cpmc snp`, `interesting`, `bug`, `needs`, `watson alignment`, `:Methylmalonic aciduria carrier`, unknown names) | < 60 each | drop |

Rules:
- The kept set is an explicit allow-list in code; an unrecognised template is dropped,
  never rendered raw. Empty and `None` argument values are omitted.
- `CLNSIG` on these pages is the old numeric ClinVar VCF code (values seen: 5, 4, 255,
  7, 1, 2, 3, 6, 0, and `|`-joined multiples). Map to words: 0 uncertain significance,
  1 not provided, 2 benign, 3 likely benign, 4 likely pathogenic, 5 pathogenic, 6 drug
  response, 7 histocompatibility, 255 other. An unmapped code is shown as the raw code.
- A ClinVar line describes the SNP's alternate allele, not the user's genotype, and is
  SNPedia's stored snapshot, not current ClinVar. The line must say both, for example
  `ClinVar (SNPedia snapshot, allele A): pathogenic for <condition>; review: <status>;
  RCV…`. Verify in the code which page (the `Rs…` SNP page or the `Rs…(A;G)` genotype
  page) feeds `Finding.content` and state it in the spec; if only genotype pages feed
  it, most of these templates never appear and the spec should say so.
- Tests: one fixture page per kept template family asserting the exact line, one
  asserting an unknown template leaves no `{{` or `}}` in the output, and one asserting
  no output ever contains `{{`, `}}`, `[[` or `]]` across the existing fixture pages.

## D3. Genoset content: same converter, no table handling (orchestrator, from data)

Measured: 570 `Gs…` pages, none contains a wiki table, 290 contain a template
(`Genoset` infobox on 283; `PMID`; `pagename`; `#show:` parser functions on criteria
sub-pages). Criteria live on separate `Gs…/criteria` pages, either as a logic
expression such as `and(rs7538876(A;A),rs801114(G;G))` (plain text, survives
conversion) or as a `#`-list using `{{#show: …}}`. So: convert with the same
converter; drop the `Genoset` infobox (magnitude/repute/summary are structured
fields); render `{{#show: page | …}}` as nothing (the link text before it already
names the genotype); no table flattening.

## D4. `genome_summary` cost: precompute per genome, live-scan fallback (orchestrator, REVISED 2026-12-10 after timing)

This replaces the earlier "in-process memo only" decision. Do not use an in-process memo.

Measured on the production genome (4,870,614 rows, 464 MB, 4 CPUs, warm page cache,
read-only):

| Statement | Time |
|---|---|
| The spec's 1.3 statement as written (CTE with per-row `upper()`/`CASE` PAR flag, `GROUP BY chrom, par`; plan: index scan + TEMP B-TREE FOR GROUP BY) | 22.5 to 23.7 s (three runs) |
| Same aggregates, `GROUP BY chrom` only, no CTE, no per-row `upper()` on chrom (plan: `SCAN variants USING INDEX idx_variants_pos`, no temp b-tree) | 12.5 to 12.6 s (two runs) |
| Four PAR range queries with the same aggregates (`WHERE chrom=? AND pos BETWEEN ? AND ?`, indexed) | 0.03 s total |
| `_carried_genotypes(None × 6)` / `_infer_ancestry()` / `_polygenic_scores(None, None, None, 0.9, None, 'coverage_desc', 1, 0)` / `count(*) FROM articles` | 1.5 / 1.2 / 1.0 / 0.2 s |
| `count(*) FROM variants`; `SELECT DISTINCT chrom` | 0.07 s; 0.38 s |

The 12.5 s form used: `SUM(ref IN ('A','C','G','T','a','c','g','t') AND alt IN (same))`
for snv, `SUM(upper(ref||alt) IN ('AG','GA','CT','TC'))` for ti, the gt sums as in the
spec, `SUM(rsid IS NULL OR rsid IN ('','.'))`, `SUM(dp)`, `COUNT(dp)`, `SUM(gq)`,
`COUNT(gq)`. Results matched the 23 s form exactly (total 4,870,614; snv 3,776,601; ti
2,531,005; Ti/Tv 2.032; no-rsID 11,058).

Why a memo is not enough: the Fly machine is configured `auto_stop_machines = "stop"`,
`min_machines_running = 0`, so the process (and any in-process memo) is gone after every
idle period. The first `genome_summary` of almost every session would pay the full scan,
and this tool is meant to be the opening call.

Decision, following the existing per-genome precompute convention
(`build_prs_precomputed.py`, run by the `webapp.py` pipeline at about line 660, writing
into the genome DB):

1. New script `build_genome_summary.py --genome <result.sqlite>` computes the 1.3
   variant statistics once (the `GROUP BY chrom` form plus the four indexed PAR range
   queries; PAR counts are subtracted in Python) and stores them in the genome DB (the
   spec chooses the storage: a small table or one JSON value in `meta`), stamped with a
   stats version constant so a later change to the statistics invalidates old rows.
2. `webapp.py` runs it after ingest, next to the PRS precompute, with the same
   failure semantics as that step (state them in the spec after reading the code).
   Keep the `webapp.py` change to the minimum number of lines: another session has
   uncommitted edits to `webapp.py` on `main` that will be merged later.
3. `genome_summary` reads the stored statistics (keyed read, milliseconds). When they
   are missing or carry another stats version it falls back to the same live scan
   through the same function (shared code, not a second implementation), and adds a
   note saying the statistics were computed live and how to precompute them. No memo.
4. Only the variant statistics are precomputed. Carried-genotype counts, ancestry,
   polygenic counts and the article count stay live (about 4 s together) because they
   depend on catalogs that change independently of the genome.
5. Targets: about 5 s with stored statistics; under 20 s on the fallback path. The
   orchestrator runs the script once per existing genome at deploy time; say so in the
   spec's rollout notes.
6. This overrides the brief's "no new build steps" constraint (brief updated).

Other facts from the same checks:
- The genome `meta` table already holds `total_variants`, `variants_with_rsid` and
  `annotation_rate` (4,870,614 / 4,859,556 / 99.8). 11,058 rows have no rsID.
- **Reported counts come from the scan/precompute, not from `meta`** (orchestrator,
  answering the spec's open question): the pass counts both anyway and the payload
  stays internally consistent; a disagreement with `meta` is a note.
- `meta` on this genome has no `subject_*` keys and has `pipeline_exit_code` = `2`.
- No `callable_regions` table.
- Genotype census over all rows: `0/1` 2,947,821; `1/1` 1,766,854; `1/0` 85,672; `0/0`
  70,267. No haploid (`1`) calls anywhere: DeepVariant calls chrX and chrY diploid in
  males. The `0/0` rows are real rows (left by multi-allelic splitting) that are neither
  het nor hom-alt: count them in their own field and do not describe the row total as
  "variants the person carries". No single-character non-ACGT alleles exist in this
  genome (the `*`/`.`/`N` handling still needs its fixture).
- Per class (n / snv / het / hom-alt): autosomes 4,738,135 / 3,682,853 / 3,002,550 /
  1,667,265; non-PAR X 114,505 / 80,594 / 20,031 / 92,739; PAR X 10,289 / 7,778 / 6,686 /
  3,515 (PAR1 9,566 rows, PAR2 723); chrY 7,673 / 5,367 / 4,222 / 3,327, all non-PAR (the
  chrY PAR ranges hold 0 rows); chrM 12 / 9 / 4 / 8; no other contigs.

## D5. `next` on `FindingsOut` and the exact-field-set test (orchestrator)

Allow exactly one edit to `tests/test_discover.py`: add `"next"` to the expected set in
`test_output_models_gain_no_fields` (about line 428). List it under "Existing
assertions affected". No other change to that file.

## D6. Scope (orchestrator)

Scope is complete as the brief states it. Other ideas from the wider conversation (text
steering pass, fun-traits lens, Claude skill) are separate work already in progress
elsewhere; do not add them here and do not raise this again as an escalation.

## D7. Remaining reviewer issues from round 3 (orchestrator)

If not already fixed by the last revision: pin the two ancestry-degradation cases to
one outcome each with distinct fixed `notes` strings; define SNV as ref and alt both in
{A,C,G,T} so `*`, `.` and `N` alleles do not count as transversions.

## D8. Sex-check bands (orchestrator, from measurement)

Measured: autosome het share 3,002,550 / (3,002,550 + 1,667,265) = 0.643; non-PAR X het
share 20,031 / (20,031 + 92,739) = 0.178; `x_het_ratio` = 0.276; non-PAR chrY rows 7,673;
haploid calls 0. Under the draft bands (male < 0.25) this clearly male genome would be
"undetermined" by a hair.

Set `X_RATIO_MALE_MAX = 0.4`, `X_RATIO_FEMALE_MIN = 0.7`, keep `Y_CALLS_MALE_MIN =
1000`, and keep "undetermined" between the bands and whenever X and Y disagree.
Reasoning to record in the spec: with two X chromosomes the het share among non-reference
calls on non-PAR X is expected to be close to the autosomal share (ratio near 1); with
one X every het call is an artefact of diploid calling (paralogous and X-transposed
regions), measured here at 0.28. The band edges leave a wide gap on both sides of the
only measurement available, and the chrY count must agree. State plainly that the bands
rest on one male genome plus this reasoning, that the value is reported as "inferred",
never as a hard label, and never alters any other result. With these constants the
production genome is inferred male; record that as the expected result of the
orchestrator's post-implementation check.

## D9. A failing `next` prerequisite check never fails the tool (orchestrator)

The hint is optional; the tool's own data was read successfully. On any exception in a
prerequisite check (including sqlite "database is locked" while `pubmed.sqlite` is being
written during an upload), omit the affected `next` string, return the result, and log
the failure server-side so it is not silent (use the logging the module already has;
state where). Do not raise. Test: a prerequisite check that raises leaves the result
intact and the string absent.

## Verification on the production genome (orchestrator, 2026-12-10, read-only)

Run from a temporary copy of the code on `genoscope-rz`; the stored-statistics path was
exercised on a temporary copy of the genome DB, deleted afterwards. The live genome DB was
not written to.

- V7b sex check: inferred `male`, `x_het_ratio` 0.276, `y_calls` 7,673, haploid 0.
- V8 totals: 4,870,614 rows; 3,776,601 SNV; 2,531,005 transitions; Ti/Tv 2.032; 11,058
  without rsID; 70,267 `0/0` rows; mean dp 39.7, mean gq 50.4. Stored and live outputs are
  identical in every field except `notes`.
- V8 timings: `build_genome_summary.py` 22 s; `_genome_summary()` with stored statistics
  3.5 to 3.6 s (target about 5 s: met); live fallback 20.3 s (target under 20 s: missed by
  a fraction of a second on a just-woken machine; acceptable because every existing genome
  is backfilled at deploy).
- V13 converter over all 260,381 SNPedia pages with wikitext: 0 exceptions, 142 s (about
  0.5 ms per page), 120.3 M characters in, 28.2 M out. Markup residue remains on 17 pages
  whose source wikitext is malformed (unbalanced brackets), for example `Rs11276`
  (`{{on chip | Illumina Human 1M}`); not handled. Real `ClinVar`, `GWAS Summary`, `omim`,
  `hgsnp` and ClinGen lines render as specified (checked on Rs237025, Rs16891982,
  Rs2032664, Rs28942084(C;T)).
- Rollout: run `python build_genome_summary.py --genome <result.sqlite>` once per existing
  genome at deploy.
