# Decisions: fun-traits (binding)

Decided by the user on 2026-12-10 unless marked "orchestrator". These close the spec's
open questions; the spec must be written for the decided option only.

## D1. Panel site with no variant row: assume reference on whole-genome uploads only (user)

- When `callable_regions` was supplied with the upload, it decides: `callable` ->
  homozygous reference (confirmed, no assumption caveat); low/no coverage -> undetermined.
- When `callable_regions` is only estimated from the VCF, `callable` permits the assumption
  below under its own caveat `assumed_reference_estimated_coverage` (added on 2026-12-22;
  every upload without a coverage file gets such an estimate, so treating it as "undetermined"
  left the panel without a single answer for a reference genotype); low/no coverage ->
  undetermined.
- When `callable_regions` is absent:
  - if the upload looks like a whole genome, assume homozygous reference and return the
    trait with caveat `assumed_reference_no_coverage_track` on each such insight plus one
    aggregate note;
  - otherwise (exome- or array-sized upload) the trait is undetermined: not returned as
    an insight, counted in a note that says why ("this upload does not look like a whole
    genome, so a missing variant row cannot be read as reference").
- "Looks like a whole genome" must be a deterministic, cheap, documented rule
  (orchestrator's proposal, the spec may refine it with reasons): total variant rows
  >= 2,000,000 (use the genome `meta` key `total_variants` when present, else
  `count(*)`) AND every autosome chr1..chr22 has at least one row (22 indexed existence
  checks). Named constant for the threshold. Measured on the production genome:
  4,870,614 rows, `meta.total_variants` present, no `callable_regions` table. Typical
  exome VCFs have tens of thousands of variants and array exports well under a million.
- Tests must cover all four branches (track confirms; track says no coverage; no track
  + WGS-like; no track + small upload).

## D2. Ancestry outside a trait's established populations: show with caveat (user)

Return the trait with caveat `outside_established_ancestry`, sorted after in-ancestry
traits. Nothing is skipped silently.

## D3. `fun` is a lens only (user)

`discover(lens='fun')` returns panel traits. The default lens stays `surprising`; no
fun insights are blended into other lenses.

## D4. v1 panel is single-SNP only; rule-based traits are deferred (orchestrator)

The research delivered 21 candidates (`panel.candidate.json`), 18 single-SNP and 3 with
multi-variant rules. v1 ships single-SNP entries only (the spec's current schema):

- Lactase persistence: ship as the single SNP rs4988235, established in EUR, with a
  panel caveat that other variants cause persistence in East African and Middle Eastern
  populations (so a "non-persistent" result outside EUR is covered by D2's caveat).
- MC1R red hair (allele count across 4 SNPs) and ABO blood group (4 variants incl. a
  1-bp insertion where the GRCh37 reference is the O allele): NOT in v1. List both in
  `panel-exclusions.md` as "needs a model (v2 candidate)". Reason: a single MC1R SNP
  would tell carriers of the other red-hair alleles they have none, and a wrong blood
  group is a worse error than a missing one.

The spec must not grow a rule engine for these.

## D5. Shipped panel comes from the verified file, not the candidate (orchestrator)

An independent verifier is checking every candidate entry and will write
`specs/fun-traits/panel.verified.json` (same schema as the candidate, entries marked
keep / fix / drop) and `specs/fun-traits/verification.md`. The implementer converts
only entries the verifier marked keep into the shipped panel format; anything else goes
to `panel-exclusions.md` with the reason. The spec's "Panel handoff" section should
name these two files as the input. Note the candidate file's shape so the conversion is
specified, not guessed: `variants[0]` has `rsid`, `chrom` (no prefix), `pos_grch37`,
`ref_plus`, `alt_plus` (list), `effect_allele_plus`; `genotype_outcomes` is keyed
`ref/ref`, `ref/alt`, `alt/alt` with `{label, text}`; plus `evidence_grade`,
`evidence_basis`, `pmids`, `populations.established_in`, `self_check`, `caveats`,
`category`, `predictiveness`.

Facts from the research that the spec and tests must respect:
- At several panel sites the GRCh37 reference allele is the trait or minor allele
  (ADH1B rs1229984, ACTN3 rs1815739, SLC24A5 rs1426654, asparagus rs4481887, OR5A1
  rs6591536). Outcomes are keyed by ref/alt genotype, never by "has the variant", and
  at these sites most people have a homozygous-alt row. A fixture must cover a trait
  whose notable outcome is `alt/alt` and one whose notable outcome is `ref/ref`.
- Several panel SNPs are palindromic (A/T or C/G). The panel states plus-strand alleles
  and the genome is plus strand, so no strand flipping is ever done at run time.

## D6. Remaining reviewer issues from round 3 (orchestrator)

If not already fixed by the last revision: the genotype row-classification rules must
be exhaustive (any row at a panel site that matches no rule makes the trait
undetermined, never an assumed reference), and the done criteria must be an explicit
list that includes `panel-exclusions.md` existing.

## D7. No converter in this feature; the orchestrator delivers the shipped panel (orchestrator)

The spec's `specs/fun-traits/build_panel.py` converter (with `ConversionBlocked`, the
parsing of `research.md` tables, generated `panel-exclusions.md` and converter tests) is
removed from scope. It is one-off transcription of about 19 entries and does not justify
shipped code, an exception type and a test suite (CLAUDE.md Rule 2).

Instead, before implementation starts the orchestrator places two finished files in the
worktree, produced from the verifier's output:
- `mcp_server/traits_panel.json` in exactly the panel schema this spec defines;
- `specs/fun-traits/panel-exclusions.md` (excluded and deferred candidates with reasons,
  including MC1R red hair and ABO as "needs a model (v2 candidate)").

Consequences for the spec: the "Panel handoff" section shrinks to "the shipped panel file
is an input delivered with this feature; after v1 it is maintained by hand under the
inclusion rules". This supersedes D5's sentence that the implementer converts entries.
The implementer never writes or edits panel entries; if the shipped panel fails the
loader (any skipped entry), the implementer stops and reports instead of editing data.
Keep the tests that guard the data: the shipped panel loads with zero skipped entries
and at least one trait; a few hard-coded literal spot checks (for example rs4988235 at
its GRCh37 position with its plus-strand alleles) so an accidental edit is caught; every
entry's outcomes cover the three genotype classes. Remove the converter tests, the
converter done-criteria and every other mention of `build_panel.py`.

The panel schema itself must therefore be complete and exact in the spec (field names,
types, limits, the reason tokens), since the orchestrator writes the file against it.

## D8. Alcohol-flush traits (orchestrator; the user can overrule at sign-off)

ALDH2 rs671 and ADH1B rs1229984 ship if the verifier keeps them. Outcome texts stay about
flushing and tolerance. One honest, brief caveat per entry is allowed; no disease-risk
statistics in the panel text. This is the only "everyday and benign health flavour"
exception besides lactose.

## D9. Genotype facts from the production genome (measured read-only, 2026-12-10)

`gt` values over all 4,870,614 rows: `0/1` 2,947,821; `1/1` 1,766,854; `1/0` 85,672;
`0/0` 70,267. No haploid calls. So `1/0` must be treated exactly like `0/1`, and `0/0`
rows (left by multi-allelic splitting) are common enough that the row-classification
rules for them matter in practice, not only in fixtures.

## D10. Plausibility guard for an assumed reference (orchestrator, 2026-12-10)

Raised by the independent verifier: at the sites where the GRCh37 reference allele is the
rare one, "an uncovered site read as reference tells most users the opposite of the
truth". Decision: in the no-row, no-coverage-track, whole-genome-like case only, if
`pop_freq` gives the `(ref;ref)` genotype a frequency below `_ASSUMED_REF_MIN_FREQ = 0.02`
in the resolved population, the trait is undetermined (`implausible_reference`) instead
of an assumed reference. No frequency available: the assumption stands with its caveat.
The spec's "Genotype determination" case 3, the undetermined-note token order, the note
order and the test list were amended by the orchestrator after the plan was approved, so
the plan needs the matching step and tests.

Measured read-only on the production genome (EUR): 5 panel traits have a het row, 3 a
hom-alt row (ACTN3, ADH1B, SLC45A2) and 11 no row. For the 11, EUR `(ref;ref)`
frequencies are 0.13 to 1.0 where `pop_freq` has rows (9 of 11; rs671 and rs61729907 have
none), so none is blocked, and the raw DeepVariant VCF (6,233,226 records, 1,517,891
RefCall) holds no record at any of the 11 positions. `pop_freq.genotype` is written
`A;G` (alleles sorted, no brackets). ACTN3's genome row carries rsID `rs1857733425`, not
the panel's `rs1815739`: the join must be by position, as the spec says.

## D11. Delivered panel (orchestrator, 2026-12-10)

`mcp_server/traits_panel.json` is delivered: 18 traits (10 grade A, 8 grade B), built
from `panel.verified.json` entries with verdict keep / keep_corrected. Coordinates,
reference base and strand of all 18 were additionally checked by the orchestrator against
Ensembl GRCh37 (18 of 18 agree). Titles, `gene`, `caveats` (user-facing only) and
`curator_note` were written by the orchestrator; outcomes, self-check questions, grades,
basis text, PMIDs and populations are the verifier's. `specs/fun-traits/panel-exclusions.md`
is delivered alongside. The implementer does not edit either file.

## D12. Panel and docstring corrections after plan review (orchestrator, 2026-12-10)

- The delivered rs4988235 entry was amended so the spec's strand/direction text guard
  holds: the three outcome sentences now contain `lactase non-persistent` (hom_ref) and
  `lactase persistent` (het, hom_alt); labels are unchanged. Verified by script: title +
  label + sentence contains `non-persistent` for hom_ref, and `persistent` without
  `non-persistent` for het and hom_alt; the hom_ref substring rule still holds. Any
  statement in `plan.md` that this check "fails today" is out of date: the delivered-panel
  pre-check is expected to pass, and nothing is blocked.
- The `discover` docstring example for the new lens is `lactose or earwax type` (both
  ship). The panel has no caffeine trait; the earlier `lactose or caffeine` wording was
  replaced in the spec and plan.
- Interpreter: `/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python` exists and is
  the one to use (mcp 1.30.0; baseline 255 tests OK and 6/6 confirmed today).
- The user signed off on shipping all 18 traits, including the alcohol-flush,
  pigmentation and ACTN3 entries.
