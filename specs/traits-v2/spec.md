# Spec: traits-v2, multi-site models in the traits panel and the `fun` lens

Status: draft for review. Stream S5 of insight surface v2. Additive to
`specs/implemented/fun-traits.spec.md` (the "first round"); every rule there stays in force
unless this spec or `decisions.md` says otherwise. `decisions.md` (D1 to D12) is binding and
is cited below as D1 ... D12. Verified content: `panel.verified.json`, `verification.md`.

Files this stream edits (and nothing else):

- `mcp_server/traits_panel.json`: schema bump to 2, new `models` list. Content is delivered
  by the orchestrator (D11, "Panel handoff"); the implementer works against fixtures until it
  lands and never edits panel entries.
- `mcp_server/tools.py`: only the `# ─── fun lens` section and the panel loader
  (`_Panel`, `_validate_trait` neighbours, `_read_panel`, `_discover_fun`, new helpers placed
  in that section).
- `tests/test_fun_traits.py`: only the edits listed under "Existing tests".
- new `tests/test_traits_v2.py`.
- `specs/mcp.spec.md`: the fun-lens sentence of the `discover` paragraph only.
- `mcp_server/schemas.py`: **no change** (the envelope already has `outcome`, `self_check`,
  `category`, `caveats`, `call`; models need no new field).

Not touched: `app.py` (`INSTRUCTIONS`), `prompts.py`, `skills/`, the `discover` docstring
(S8 rewrites model-facing text), `genome_summary` (its `_load_panel().traits` check at
`tools.py:2539` stays correct because the panel keeps single-SNP traits).

## Goal

The fun lens of `discover` knows only single-SNP traits, so the two things people ask about
most, blood group and red hair, are missing, and three shipped answers (lactose tolerance,
PTC bitter taste, secretor status) are wrong or incomplete whenever more than one site
matters. Add a **multi-site model** type to the traits panel: a model reads several sites,
turns them into named allele counts and applies one of three small closed rule types to get
an outcome. The lens evaluates models next to single-SNP traits and returns them in the same
insight envelope. Five verified models ship (ABO blood group, MC1R red hair, lactase
persistence, TAS2R38 bitter taste, FUT2 secretor status) together with one new single-SNP
trait (photic sneeze). The engine is strict about what counts as evidence: exact allele
matching including indels, any non-exact row at a model site makes that site unread, and the
model is a non-determination (reported, with its reason) unless the remaining sites force the
outcome under D6 (for ABO and FUT2 that is never a determinate outcome), and a missing row is read as reference only on a whole-genome-like upload.

## Non-goals

- Eye- and hair-colour prediction models, Rh(D), the held Galaxolide trait (D7), any new
  single-SNP trait other than photic sneeze.
- A fourth rule type, per-model no-call policies, phasing, haplotype inference, joint
  population frequencies (`rarity` is null for models, see "Insight fields").
- Handling structural variants (the 5.8 kb ABO deletion in `verification.md` is not
  detected; stored small-variant rows only).
- Changing the single-SNP trait path: `_classify_site_row`, `_determine_genotype`, the trait
  schema, trait ordering and trait notes keep their exact current behaviour.
- A converter script (D11) and any edit of `INSTRUCTIONS`, prompts, skills or tool
  docstrings.
- Instructions/skill text and ranking across lenses (streams S8, S7).

## Current behaviour (grounded)

- `_load_panel()` / `_read_panel()` validate `traits` only, accept only
  `schema_version == 1`, return `_Panel(traits, skipped, fatal)`; a malformed entry is skipped,
  logged once at ERROR on logger `genoscope.panel`, and counted in a note.
- `_determine_genotype` classifies rows at one position with `_classify_site_row`, which
  deliberately `ignore`s anchored indel rows at a SNV site and accepts only single-base
  alleles, so it cannot represent an indel site.
- Undetermined single-SNP traits are not returned, only counted in a note.
- `_discover_fun` ranks by `(low_confidence_call, outside_or_unknown_ancestry, grade_ord,
  file_index)`.
- `Insight` already carries `outcome`, `self_check`, `category`, `caveats`, `call`.
- The shipped panel has 18 single-SNP traits, including `lactase_persistence` (rs4988235),
  `bitter_taste_ptc`, `secretor_status_fut2`. The first-round test file pins schema version 1
  and the single-SNP lactase entry (see "Existing tests").

## Panel file, schema version 2

```
{
  "schema_version": 2,                    // exactly 2; anything else is fatal
  "panel_version": "...", "build": "GRCh37", "inclusion_rules": "...",   // as before
  "traits": [ <trait>, ... ],             // required list (may be empty when models is non-empty); unchanged trait schema
  "models": [ <model>, ... ]              // new; optional (absent = []), must be a list if present
}
```

Loader changes:

- `schema_version` other than the integer `2` -> fatal `unsupported schema_version (expected 2)`
  (version 1 is not accepted: a v1 file has no models and the shipped file is v2; fixtures
  in tests move to 2, see "Existing tests").
- `traits` stays a required list in v2 (missing or not a list -> the existing wrong-shape
  fatal, unchanged); it may be `[]` when `models` is non-empty. `models` present but not a
  list -> the same wrong-shape fatal.
- Fatal `traits_panel.json has no traits` only when `traits` and `models` are both empty.
- `_Panel` gains `models: list = field(default_factory=list)` as its last field, so existing
  positional construction still works.
- `traits` are validated exactly as today; then each model by `_validate_model`.
- Panel-level uniqueness now spans traits and models, first valid in file order wins, traits
  before models: `id` (`duplicate_id`), every site `rsid` (`duplicate_rsid`), every site
  `(chrom, pos)` (`duplicate_site`). This is what forces the three retired single-SNP entries
  out (D9): a model sharing a site with a still-present trait is skipped as `duplicate_site`.
- Skipped models are reported in the existing skipped note, `{id}: {reason}`; an entry with no
  usable id renders as `#m<model_index>` (0-based in the `models` list).
- `file_index` of a model is `len(data["traits"]) + model_index` (models sort after traits
  in the final tiebreak, in file order).
- New category `blood_group` (D4): added to `_FUN_CATEGORIES` and `_FUN_CATEGORY_PHRASE`
  (`"blood group"`). It is valid for traits too.

### Model entry

All keys required unless marked optional. String rules (stripped, length on stripped string,
raw value stored) are the first-round rules.

| key | rule |
|---|---|
| `id` | slug `^[a-z][a-z0-9_]{2,40}$` |
| `title` | 1-80 chars |
| `category` | as traits (now including `blood_group`) |
| `gene` | optional, non-empty string |
| `sites` | list of 2 to 8 site objects (below) |
| `counters` | non-empty list of counter objects (below) |
| `rule` | one rule object (below) |
| `pre_checks` | optional list; each `{"type": "not_all_assumed"}` (closed set, see "Pre-checks") |
| `outcomes` | object, keys `^[A-Za-z][A-Za-z0-9_]{0,30}$`, each `{label, sentence, indeterminate?}` |
| `self_check`, `evidence`, `populations`, `caveats`, `curator_note` | exactly as traits (`evidence.grade` A or B, `populations` from `AFR AMR EAS EUR SAS`) |

**Site** `{rsid, chrom, pos, ref, alt, strand, role?}`: `rsid` `^rs[0-9]+$`; `chrom` `"1"`..`"22"`;
`pos` positive int, GRCh37; `strand` the literal `"+"`; `ref`/`alt` are strings of `A C G T`,
length 1 to 50, different from each other, **plus strand, VCF-style left-aligned**. If either
has length > 1 the site is an indel site and the two must share their first base
(`ref[0] == alt[0]`); equal-length multi-base alleles (MNV) are rejected. `role` optional
non-empty string, maintainer-only, never emitted. Site spans `[pos, pos+len(ref)-1]` of two
sites **on the same chromosome** of one model must not overlap; sites on different
chromosomes are never compared (no token, such a model loads). Reason tokens: `bad_sites`
(not a list / wrong count / a repeated `rsid` within the model's `sites`),
`bad_site.rsid|chrom|pos|ref|alt|strand|role` (a missing required site key gives the token
of that key, not `missing_key`), `overlapping_sites`, `unknown_key` (any other key at any
nesting level, including the verified file's `literature`, `type`, `palindromic`: the
orchestrator folds them into `curator_note`). `missing_key` is only for a missing top-level
model key.

**Counter** `{name, terms: [{site, allele}]}`: `name` `^[A-Za-z][A-Za-z0-9_]{0,15}$` (so the shipped `R` and `n` are valid), unique in the
model; `terms` non-empty, each `site` an rsid of this model (no repeats within one counter),
`allele` `"alt"` or `"ref"`. A counter's value is the sum, over its terms, of the number
(0, 1 or 2) of copies of that site's `alt` (or `ref`) allele. Range 0 to `2 * len(terms)`.
Every site must appear in at least one counter. Token `bad_counters` covers: counters not a
non-empty list, a missing or malformed `name`/`terms`/`site`/`allele` in a counter or term
(not `missing_key`), a duplicate name, an unknown site rsid, a repeated site within one
counter, a site in no counter.

**Rule** (closed set of three; `outcome` values are keys of `outcomes`):

1. `lookup` (ABO, TAS2R38, FUT2):
   `{"type":"lookup","counters":[names],"rows":[{"when":[ints],"outcome":K,
   "outcome_if_ancestry":{<pop|"unknown">:K}?,"note":str?}],"default":K}`.
   `when` has one integer per listed counter, each within that counter's range; no two rows
   have the same `when`; `default` is the outcome for a tuple with no row (ABO uses it for
   every pattern with unequal B markers). `outcome_if_ancestry` is the **ancestry gate**
   (D3): keys are codes from `AFR AMR EAS EUR SAS` or `"unknown"`; when the resolved
   population (caller or inferred, `None` = `"unknown"`) is a key, that outcome replaces the
   row's `outcome`.
2. `thresholds` (MC1R): `{"type":"thresholds","counter":name,"bands":[{"min":int,"outcome":K}]}`;
   `bands[0].min == 0`, `min` strictly increasing and within the counter range; the outcome is
   that of the band with the greatest `min` <= the counter value.
3. `any_allele` (lactase): `{"type":"any_allele","counter":name,"present":K,"absent":K}`;
   `present` if the counter is >= 1 else `absent`.

Tokens (a missing or malformed key inside `rule`, a row or a band gives the token of that
part, never `missing_key`): `bad_rule.type` (missing, not a string or not one of the three);
`bad_rule.counters` (lookup: `counters` not a list of this model's counter names);
`bad_rule.counter` (thresholds / any_allele: `counter` missing or not a counter name of the
model); `bad_rule.rows` (a row missing or with a malformed `when`/`outcome`/`note`/
`outcome_if_ancestry`, wrong-length or out-of-range `when`, duplicate `when`, bad ancestry
key); `bad_rule.default` (`default` missing or not a string); `bad_rule.bands` (a band missing `min`
or `outcome`, `min` rules broken); `bad_rule.outcome`. One rule for outcome references:
a missing or wrong-typed `outcome`/`default` gives the token of its part (`bad_rule.rows`,
`bad_rule.bands`, `bad_rule.default`); a well-typed string that is not a key of `outcomes`
gives `bad_rule.outcome` everywhere (rows, `outcome_if_ancestry` values, bands, `default`);
`present` / `absent` always give `bad_rule.outcome` (missing, non-string or unknown); `bad_rule.unused_outcome` (an
outcome key no rule part can reach, `default` counted as reachable). Each token is produced
by exactly one mutation in test E.

**Outcomes**: `label` 1-40 chars, `sentence` 1-220 chars ending `.` (same as traits);
optional `indeterminate: true` marks an outcome that is **not a prediction** (ABO
"not predictable", FUT2 "unclear", TAS2R38 "unusual"). At least one outcome must be
non-indeterminate.

Tokens `bad_outcomes.<key>` (a malformed outcome entry, including `indeterminate` present
with a value other than `true`, e.g. `false` or a string), `bad_outcomes` (no determinate
outcome). Because `bad_rule.*` is checked first, an `outcomes` value that is not an object or is
empty is reported as `bad_rule.outcome` (every reference is unknown) and never as
`bad_outcomes`; `bad_outcomes` is reachable only through "no determinate outcome". Sentences are shown whole (D1.5): no truncation anywhere.

**Terms (used throughout, nothing else is used).** A *determinate outcome* is a rule
outcome without `indeterminate: true`. An *indeterminate outcome* is a rule outcome with it.
A *non-determination* is an engine result that has no outcome, only a reason token (steps
1 to 5 below). A model result is exactly one of the three. "Determined" is not used.

**Pre-checks.** One member in the closed set: `not_all_assumed`: if **no site is called
or confirmed by the coverage track** (every site result is assumed or unread) and at least
one site is assumed, the result is a non-determination with reason `all_sites_assumed`. It is
evaluated in step 4, before the monotone step, in exactly this form: one no-call,
unexpected-allele or `implausible_reference` site next to assumed sites therefore does not
let a result rest solely on assumed sites. (With no assumed site, i.e. all sites unread,
the check does not fire and step 5 gives the specific reason.) TAS2R38 declares it (joint
reference guard); ABO does not (all-missing = O/O is common, D10 of round 1 does not block
it). The verified prose pre-checks map as: "b != b2 -> indeterminate" = `default`
of ABO's lookup (no row has unequal B counters); "b + o2 > f" = the explicit
`indeterminate` rows of the table; the ancestry gate = `outcome_if_ancestry` on the
(1,1,1,0) row; "unexpected ALT / no-call / conflicting / overlapping row" = engine rule
below. A test enumerates all 81 ABO count tuples to prove nothing is lost.

Unreadable/malformed model checking order (first failing wins): `not_object`, `unknown_key`,
`missing_key`, `bad_id`, `bad_title`, `bad_category`, `bad_gene`, `bad_sites`, `bad_site.*`,
`overlapping_sites`, `bad_counters`, `bad_rule.*`, `bad_pre_checks`, `bad_outcomes*`,
`bad_self_check`, `bad_grade`, `bad_basis`, `bad_pmids`, `bad_populations`, `bad_caveats`,
`bad_curator_note`; then the panel-level `duplicate_*`.

### Worked example (FUT2; abridged only where marked)

```json
{"id":"secretor_status_fut2","title":"Secretor status (FUT2, European and East Asian variants)",
 "category":"immunity","gene":"FUT2",
 "sites":[{"rsid":"rs601338","chrom":"19","pos":49206674,"ref":"G","alt":"A","strand":"+"},
          {"rsid":"rs1047781","chrom":"19","pos":49206631,"ref":"A","alt":"T","strand":"+"}],
 "counters":[{"name":"null","terms":[{"site":"rs601338","allele":"alt"}]},
             {"name":"weak","terms":[{"site":"rs1047781","allele":"alt"}]}],
 "rule":{"type":"lookup","counters":["null","weak"],"default":"indeterminate","rows":[
   {"when":[0,0],"outcome":"secretor"},{"when":[0,1],"outcome":"secretor"},
   {"when":[0,2],"outcome":"weak_or_non_secretor"},{"when":[1,0],"outcome":"secretor"},
   {"when":[1,1],"outcome":"weak_or_non_secretor"},{"when":[1,2],"outcome":"indeterminate"},
   {"when":[2,0],"outcome":"non_secretor"},{"when":[2,1],"outcome":"indeterminate"},
   {"when":[2,2],"outcome":"indeterminate"}]},
 "outcomes":{"secretor":{"label":"Secretor (likely)","sentence":"..."},
             "indeterminate":{"label":"Secretor status unclear","sentence":"...","indeterminate":true}},
 "self_check":"...?","evidence":{"grade":"A","basis":"...","pmids":["12692541"]},
 "populations":["EAS","EUR"],"caveats":["..."]}
```
(`...` stands for the verified text; the other two outcomes are omitted here.)
Other rules: MC1R `{"type":"thresholds","counter":"R","bands":[{"min":0,"outcome":"no_R"},
{"min":1,"outcome":"one_R"},{"min":2,"outcome":"two_R"}]}` with `R` a six-term counter of
`alt` alleles; lactase `{"type":"any_allele","counter":"n","present":"persistent",
"absent":"non_persistent"}` with `n` a five-term counter; TAS2R38 counter `ala262` is
`{"site":"rs1726866","allele":"ref"}` (the reference allele G is Ala262); ABO counters
`f` (rs8176719 `alt` = TC), `b` (rs8176746 alt), `b2` (rs8176747 alt), `o2` (rs41302905 alt)
and the gated row `{"when":[1,1,1,0],"outcome":"B","outcome_if_ancestry":
{"AFR":"indeterminate_b_or_a","unknown":"indeterminate_b_or_a"}}` (D13: its own
outcome, an indeterminate one).

### Panel handoff (D11)

The orchestrator writes `mcp_server/traits_panel.json` from `panel.verified.json` once this
spec is accepted; no converter is built. Binding conversion rules, so tests can rely on them:

- `schema_version` 2; `panel_version` bumped; `inclusion_rules` text updated (rule 6 no longer
  "single SNP only"; models are allowed under the rules of this spec).
- Remove the single-SNP entries `lactase_persistence`, `bitter_taste_ptc`,
  `secretor_status_fut2`; the models take **those ids** (D9). Append `photic_sneeze`
  (verified `entry`, as a single-SNP trait, category `senses`, grade B, `["EUR"]`, D8).
  Result: 16 traits, 5 models. Models, in this order: `abo_blood_group`, `red_hair_mc1r`,
  `lactase_persistence`, `bitter_taste_ptc`, `secretor_status_fut2`.
- Keep verified `outcome` keys unchanged as model outcome keys (`O A B AB indeterminate`;
  `no_R one_R two_R`; `non_persistent persistent`; `strong_taster taster non_taster
  intermediate unusual`; `secretor weak_or_non_secretor non_secretor indeterminate`) and
  the verified labels, sentences, self-checks, evidence, populations and caveats verbatim.
  Mark `indeterminate: true` on ABO `indeterminate`, FUT2 `indeterminate`, TAS2R38 `unusual`.
- Counter names: ABO `f b b2 o2`; MC1R `R`; lactase `n`; TAS2R38 `p49 ala262 val296`; FUT2
  `null weak`. Rule rows come from the verified table (`when` in `input_alleles` order).
- Rule-type mapping: verified `count_table` -> `lookup` (ABO, TAS2R38, FUT2); `allele_count`
  -> `thresholds` (MC1R; the `">=2"` string row becomes the band `{"min":2,...}`);
  `any_allele` stays `any_allele` (lactase; its rows `n=0` / `n=1` / `">=2"` become
  `absent` = `non_persistent` and `present` = `persistent`). Lookup `default`: ABO
  `indeterminate`, FUT2 `indeterminate`, TAS2R38 `unusual` (the verified tables are complete
  for FUT2 and TAS2R38, so their default is unreachable but required). Verified table
  `outcome_if_ancestry` carries over to the lookup row of the same name.
- TAS2R38 gets `pre_checks: [{"type": "not_all_assumed"}]`, which is the verified
  `rule.joint_reference_guard`; no other model gets a pre-check.
- Drop (or fold useful text into `curator_note`): `reasons`, `changes`, `checks`,
  `no_call_behaviour`, `populations_note`, `rule.assumptions`, prose `rule.pre_checks`,
  `rule.inputs`, `rule.input_alleles`, `rule.phasing`, `rule.phasing_assumption`,
  `rule.no_phasing_needed`, `rule.replaces`, `rule.resolution`,
  `rule.weak_alleles_not_counted`, `rule.joint_reference_guard`, and in each table row
  `why`, `alleles`, `diplotype`, `alternatives`, `alternatives_same_outcome`; in each site
  `literature`, `type`, `palindromic`. `no_call_behaviour` is dropped because D6 makes the
  policy global. Every key that is not dropped or mapped above must be a key of this
  spec's schema, otherwise the loader reports `unknown_key` and the implementer stops.
- The panel title/label limits (80/40) hold for the verified text (checked: longest
  sentence 194 chars).
- `specs/fun-traits/panel-exclusions.md` is not touched (it still lists MC1R and ABO as
  "needs a model (v2 candidate)", which a first-round test pins). Flagged for cleanup by
  the orchestrator, not by this stream (CLAUDE.md rule 6).

If the delivered panel fails the loader the implementer stops and reports; it does not edit data.

## Engine in the fun lens

### Evaluation of one model

Inputs: the model, the genome connection, `ctx` (the existing `_FunCtx`, extended with a
memo for indel evidence), the resolved population `pop` (`None` = unknown) and `ref_freq`
per site rsid: the frequency of the genotype label `{ref};{ref}` (the site's plus-strand
`ref` twice) from `pop_freq`, as for traits. Model site rsids are added to the rsid list
passed to `_fun_pop_freq`, together with the traits' rsids, in the same single query; the
result fills `ctx.ref_freq`. An **indel site has no `implausible_reference` guard** (`pop_freq`
holds single-base plus-strand labels, so a label such as `T;T` for rs8176719 does not exist
and no frequency is looked up for sites whose `ref` or `alt` is longer than one base). Steps, in this order; the first that ends
the evaluation wins:

**1. Indel-evidence gate (D2).** If any site is an indel site: the model is evaluated only
when `ctx.looks_wgs(gn)` is true **and** the genome stores at least `_INDEL_EVIDENCE_MIN`
(named constant, `10_000`) indel rows. An indel row is a row with `length(ref) <> length(alt)`
whose `alt` consists only of `ACGT` (so placeholders, `*` and unsplit multi-allelic ALTs do
not count). Counted with a bounded query
(`SELECT count(*) FROM (SELECT 1 FROM variants WHERE ... LIMIT _INDEL_EVIDENCE_MIN)`), once
per request, memoised on `ctx`. Failing either condition -> not determined, reason
`no_indel_evidence`, sentence `this upload does not show small-insertion/deletion calls`.
No site is read. This gate applies even if an indel-site row exists.

**2. Site determination** for each site (`_determine_model_site`), with `W =
coverage.SPAN_WINDOW = 1000`. Fetch rows with `chrom IN (c, 'chr'+c)` and
`pos BETWEEN site.pos - W AND site.pos + len(site.ref) - 1`, same ordering as `_site_rows`
(weakest evidence first). Keep only rows whose span `[pos, pos+len(ref)-1]` overlaps the site
span; others are ignored. A row that starts upstream counts only when its ALT is called: a
`0/0` row is the unused half of a split record and removes nothing. Classify each overlapping row (ALT upper-cased, REF upper-cased):

| row | class |
|---|---|
| ALT contains `,` | `unexpected_allele` |
| `pos == site.pos`, `REF == site.ref`, `ALT == site.alt` | `match` |
| `pos == site.pos`, `REF == site.ref`, ALT in `{".", "<NON_REF>", "<*>"}` | `match` (reference-only row) |
| `pos == site.pos`, `REF == site.ref`, any other ALT (including `*`, a longer or shorter ALT) | `unexpected_allele` |
| `pos == site.pos`, single-base `REF` in `ACGT` different from a single-base `site.ref` | `ref_mismatch` (panel or strand wrong; hard, see 3) |
| any other overlapping row (a different-length REF at the site, an MNV, a called deletion starting upstream that spans the site) | `unexpected_allele` |

This is the D1.4 / brief rule: any row overlapping a site that is not the exact expected
REF/ALT makes that site unread (`unexpected_allele`, handled by step 5); the model is then a
non-determination unless the remaining sites force the outcome under D6 (for ABO and FUT2 never
a determinate outcome, as the enumeration test proves), and it deliberately replaces the
single-SNP rule that ignores anchored indels. Matching rows are then reduced exactly as
`_determine_genotype` does today (no-call or odd `gt` -> `no_call`; an allele outside
`{ref, alt}` -> `unexpected_allele`; prefer non-reference rows over `0/0` siblings;
two different genotypes -> `conflicting_rows`), giving the number of `alt` copies (0, 1, 2)
and the `call_row`. With no overlapping row at all, the existing missing-row branch applies
unchanged, shared with the single-SNP path (factored into one helper used by both, with the
single-SNP behaviour byte-identical, checked at `site.pos`): a supplied callable interval ->
confirmed, 0 copies; an excluded call, low depth or a gap in the track -> `no_coverage`; else
(no track, or only estimated depth) not WGS-like -> `not_wgs`; else (SNV sites only)
`ref_freq` of the site's rsid below 0.02 -> `implausible_reference`; else **assumed
reference**, 0 copies. A site result is one of
called / confirmed / assumed / unread (reason token) / `ref_mismatch`.

**3. Hard stop.** Any site with `ref_mismatch` -> not determined, reason `ref_mismatch`;
logged once per process per model id at ERROR with the genome REF and panel REF (reuses
`_REF_MISMATCH_LOGGED`).

**4. Pre-checks.** `not_all_assumed` (if declared): no site is called or confirmed (every
site is assumed or unread) and at least one is assumed -> non-determination, reason
`all_sites_assumed`. Evaluated here, before step 5, so the monotone step never runs on a
model whose sites are all assumed or unread.

**5. Rule with the one no-call policy (D6, "monotone").** Let U be the unread sites.
- U empty: compute counters from the 0/1/2 alt copies, apply the rule, apply the ancestry
  override (`outcome_if_ancestry` for `pop` or `"unknown"`), done.
- U non-empty: enumerate every assignment of 0, 1 or 2 alt copies to each unread site
  (at most 3^8; a counter term with allele `ref` at an unread site contributes
  `2 - the assumed alt copies`), compute the outcome for each (rule plus ancestry
  override); assumed and confirmed sites keep their 0 alt copies. If all give
  **one** outcome key (determinate or indeterminate), that outcome stands (the unread
  sites cannot change it) and the insight carries the caveat
  `unread_sites_do_not_change_outcome: <rsids>`. Otherwise the result is a
  non-determination whose reason is the one among the unread sites' reasons that comes
  first in `_FUN_UNDETERMINED_ORDER` (`ref_mismatch` is in the constant but never reaches
  here, step 3 ends first). The constant is **unchanged**: `("no_call",
  "unexpected_allele", "ref_mismatch", "conflicting_rows", "no_coverage", "not_wgs",
  "implausible_reference")`. No ancestry-dependent branch.
- Consequences (each has a test): lactase with a persistence allele called at any site stands
  whatever the other four sites show; MC1R `R >= 2` from called sites stands, `R <= 1` with
  an unread site is not determined; ABO and FUT2 never produce a
  determinate outcome with an unread site, for `EUR`, `AFR` and unknown ancestry (a test
  enumerates every unread-site subset of ABO and FUT2 and asserts no determinate outcome is
  forced, which is what makes D1.4 hold: an overlapping
  non-exact row at an ABO site can never yield a blood group, and a no-call never
  defaults to O). TAS2R38 is the exception, by enumeration of the verified table: with
  `rs10246939` unread and (`p49` = 0, `ala262` = 2), or with `rs713598` unread and
  (`ala262` = 2, `val296` = 0), all three completions give `intermediate`, so
  `intermediate` stands with `unread_sites_do_not_change_outcome`; in both cases the two read
  sites are reference, which the `not_all_assumed` pre-check (step 4) guards when they are
  merely assumed. Other TAS2R38 unread subsets force at most `unusual` (an indeterminate
  outcome, which stands with the same caveat) or nothing. A result that stands because of
  the rule never rests on an unread site.

A non-WGS-like genome therefore never yields an assumed-reference model result: a missing
row there is `not_wgs`, an unread site, and the model has an outcome only if the called
sites force it (D1, brief).

Result dataclass `_ModelEval` (a determinate or an indeterminate outcome has `outcome_key`
set, a non-determination has `reason` set): `outcome_key | None`, `reason | None`, `sites` (per-site
result), `forced_unread` (rsids), `call_rows`, `assumed` (rsids), `confirmed` (rsids).

### Ancestry gate input (D14)

The `pop` used by `outcome_if_ancestry` (the "gate population") is not always the
displayed population. It is the caller's `population` when one was supplied; when the
population was inferred it is the inferred superpopulation only if the inference is
decisive (top posterior >= 0.99 and AFR posterior <= 0.01, constants
`_ANCESTRY_DECISIVE_MIN`, `_ANCESTRY_DECISIVE_MAX_AFR`), else `None` (read as `"unknown"`).
Why these numbers: the naive-Bayes posterior is overstated (LD-correlated markers, see the
`infer_ancestry` note), so the gate asks for the model's own claimed error to be at most 1%
rather than a bare argmax. Rarity phrases and the ancestry caveats keep using the displayed
population. `_discover_population` returns it as its fifth value; `_discover_fun` takes it
as `gate_pop`.

### Insight fields for a model

Same envelope as traits; differences only:

| field | value |
|---|---|
| `id` | the model `id` (not an rsid) |
| `kind`, `source` | `"trait"`, `"curated_panel"` |
| `title` | `"{title}: {label}"` for a determinate or an indeterminate outcome; `"{title}: not determined"` for a non-determination |
| `why` | `"A curated {category_phrase} prediction from {n} DNA sites that you can check against your own experience (curated evidence grade {grade})."` (`n` = number of sites) |
| `gene` | `model.gene` or null |
| `genotype` | null (several sites, no single `(A;G)`) |
| `rarity` | null: `pop_freq` holds single-site genotype frequencies and no joint frequency exists, so none is invented |
| `evidence` | as traits (prefix `_FUN_BASIS_PREFIX`, retracted PMIDs removed with `curated_citation_retracted`) |
| `call` | **null for a non-determination** (no rows are reported for it); for a determinate or an indeterminate outcome: null when no row was called, else the `CallQuality` of the weakest called row (a low-confidence row if any, else the lowest `gq`); `low_confidence` true if any called row is low confidence |
| `outcome` | outcome `sentence` whole (D1.5) for a determinate or an indeterminate outcome; `"Not determined: {reason text}."` for a non-determination |
| `self_check` | `model.self_check` for a determinate outcome; **null** for an indeterminate outcome or a non-determination |
| `category` | `model.category` |
| `clump_size` | 1 |
| `next` | `query_variant(chrom='<stored chrom>', pos=N)` for each called site in site order, at most three; then `search_literature(pmid=...)` as for traits (first PMID in the corpus, not retracted). Assumed or unread sites get no `query_variant`. Same for an indeterminate outcome. Empty list for a non-determination (no `search_literature` either) |

Reason texts (`{reason text}`): `no_call` "a site has a missing or incomplete genotype call";
`unexpected_allele` "a site has an unexpected allele or a row that does not exactly match the
expected variant"; `conflicting_rows` "a site has conflicting rows"; `ref_mismatch` "the
reference base in this genome disagrees with the panel"; `no_coverage` "the coverage track
does not confirm a site"; `not_wgs` "this upload does not look like a whole genome, so a
missing variant row cannot be read as reference"; `implausible_reference` "a site has no
variant row but the reference genotype is rare in this ancestry, so a missed call is more
likely"; `no_indel_evidence` "this upload does not show small-insertion/deletion calls";
`all_sites_assumed` "no site is called or confirmed by a coverage track, so a coverage gap
is more likely than a true all-reference result".

**Caveats**, in this order. For a determinate or an indeterminate outcome: `model.caveats`;
`low_confidence_call` (any called row); `assumed_reference_no_coverage_track`, or
`assumed_reference_estimated_coverage` when the assumption rests on estimated depth, and
`assumed_reference_sites: <rsids>` when any site is assumed (D1.5: the caveat accompanies
the result whenever it rests on missing rows); `confirmed_reference_by_coverage` when any
site is confirmed; `unread_sites_do_not_change_outcome: <rsids>`;
`outside_established_ancestry` or `ancestry_unknown` (same rule as traits, on
`model.populations`; D3: the gate is separate and stricter, the first-round "show with
caveat" rule still applies to everything else); `curated_citation_retracted`; then
`indeterminate_result` for an indeterminate outcome only. For a **non-determination** the
list is only `model.caveats`, `curated_citation_retracted` and `not_determined_<reason>`:
no `low_confidence_call`, no assumed/confirmed/unread caveats, no ancestry caveat (no
prediction is made, so none of them applies), and `call` is null.

Literal formats (tests pin them): `assumed_reference_sites: <rsids>` and
`unread_sites_do_not_change_outcome: <rsids>` are one string each, the caveat name, a colon,
one space, then the rsids joined by `", "` (comma and one space) in the order of the
model's `sites` list, e.g. `assumed_reference_sites: rs8176719, rs8176746, rs8176747,
rs41302905`. The rsids of `confirmed_reference_by_coverage` are not listed (token only,
as for traits).

### Ordering, counts, notes

- Sort key becomes `(not_determinate, low_confidence_call, outside_or_unknown_ancestry,
  grade_ord, file_index)` where `not_determinate` is true for an indeterminate outcome or a
  non-determination (false for every single-SNP trait and every determinate outcome, so trait
  order is unchanged). For a non-determination `low_confidence_call` and
  `outside_or_unknown_ancestry` are false (it has no call and no ancestry caveat). Models
  with an indeterminate outcome or a non-determination therefore sort after every result with
  a determinate outcome, with their reason (brief item 2).
- `total_matches` counts models (any of the three result kinds) plus eligible traits.
  Models are never in the existing trait note ("panel trait(s) could not be determined ...
  and are not shown"); that note and the `not_wgs` / `implausible_reference` why-notes keep
  counting single-SNP traits only, with unchanged text.
- New note, only when at least one model is a non-determination (indeterminate outcomes are
  not counted), placed after the `implausible_reference` why-note, exact text:
  `{n} model(s) were not determined from this genome and are listed after every result with
  a determinate outcome ({reason}: {k}, ...)`. The wording deliberately avoids the phrase
  "could not be determined", so the first-round trait-note filters (`assertInvariant`,
  `test_shipped_panel_limit_25_is_not_error_out`) cannot match it. Reasons appear in this
  full order, zero counts omitted, `, ` separated: `no_call`, `unexpected_allele`,
  `ref_mismatch`, `conflicting_rows`, `no_coverage`, `not_wgs`, `implausible_reference`,
  `no_indel_evidence`, `all_sites_assumed`. This is `_FUN_UNDETERMINED_ORDER` (unchanged)
  followed by the two model-only reasons, as a new constant
  `_FUN_MODEL_UNDETERMINED_ORDER = _FUN_UNDETERMINED_ORDER + ("no_indel_evidence",
  "all_sites_assumed")`.
- The assumed-reference note counts every model result that carries its caveat
  (`assumed_reference_no_coverage_track` or `assumed_reference_estimated_coverage`), that is a determinate or an indeterminate outcome
  (e.g. ABO forced to "not predictable" with an assumed site) with at least one assumed site,
  along with traits; a non-determination never counts. Text unchanged.
- Full note order: population notes; skipped-entries note; undetermined-traits note;
  `not_wgs` why-note; `implausible_reference` why-note; models-not-determined note;
  assumed-reference note; withheld note; empty-result note.
- Evidence filter applies to models as to traits; `withheld_below_evidence` counts both.
- Count invariant (updated): `total_matches + withheld_below_evidence + (traits not
  determined, from the trait note) == valid traits + valid models` (models are always in
  `total_matches` or `withheld_below_evidence`).
- Rank within a page and `limit`/`offset` paging are unchanged.

### Performance and observability

At most one range query per model site (index `chrom,pos`; at most 5 models x 8 sites, in
practice 19 sites) plus one bounded indel-evidence count per request, memoised. On a genome
with no indel rows the count scans the table once; accepted (a few seconds on 4.87M rows is
not a hot path, and `looks_wgs` already runs per-chromosome probes). The malformed-entry log
line is the existing once-per-load ERROR on `genoscope.panel`; a `ref_mismatch` logs once per
process per model id. No new log channel and no usage-log field.

## Existing tests: every edit to `tests/test_fun_traits.py`

Only these; each is forced by the schema bump or by the replaced ids.

1. `_panel_obj`: `"schema_version": 1` -> `2`.
2. `LoaderTests.test_fatal_causes_have_exact_strings`: the `schema_version=2` case becomes
   `schema_version=1`; all three string expectations become
   `unsupported schema_version (expected 2)`.
3. `LensDegradationTests.test_panel_fatal_degrades_with_note`: expected note ends
   `(expected 2)` (the test still uses 9 as the bad value).
4. `ShippedPanelTests._lactase` and `test_rs4988235_literals`: lactase is now a model, so
   `_lactase` looks up the site `rs4988235` among the sites of model `lactase_persistence`;
   the position/allele literals are unchanged (`2`, `136608646`, `G`, `A`, `+`), and
   `populations == ["EUR"]`. The first-round sentence rule (must contain `rs4988235` or
   `this variant`) is replaced by: the `non_persistent` sentence contains
   `non-persistent` and none of `none of the known`, `no known`, `any known`,
   `known lactase`.
5. `ShippedLensTests.test_lactase_strand_and_direction_guard`: builds a v2 panel containing
   only the shipped model `lactase_persistence` (from `tools._load_panel().models`) and
   uses one row at rs4988235 (`0/1`, `1/1`) or none with `wgs=True`; asserts
   persistent/non-persistent by `outcome` text, found by insight id `lactase_persistence`.
6. `ShippedLensTests.test_shipped_panel_limit_25_is_not_error_out`: copies `traits` and
   `models`; the count line compares with `len(traits) + len(models)`; docstring "18" ->
   "21". Its note filter (`"could not be determined" in n`) is **not edited**: the models
   note is worded "were not determined" (see "Ordering, counts, notes") and does not match,
   so the summed term still covers traits only. Models that are non-determinations (in that
   fixture, wgs=True and no rows: at least ABO `no_indel_evidence` and TAS2R38
   `all_sites_assumed`) are counted once, in `total_matches`. A test in `test_traits_v2.py`
   asserts the models note does not contain "could not be determined".

No other first-round test pins the panel content (checked: the only other reference to
panel entries by id is the lactase code above). If implementation finds another, list it in
the plan before editing.

## Tests: `tests/test_traits_v2.py`

Style: hermetic fixtures reusing `FunCase`, `_genome`, `with_panel`, `_panel_obj` from
`tests/test_fun_traits.py` (imported as `from test_fun_traits import ...`, the repo's
existing cross-module style). Every test docstring states why it matters (rule 8). No skips
(a missing input file fails). Real panel = `mcp_server/traits_panel.json`; real engine =
`discover(lens='fun', population=...)`.

**A. Oracle from the verified file (all five models).** Load
`specs/traits-v2/panel.verified.json` (assert it exists; fail otherwise). For each
`entries[*]` with `kind == "model"` and each row of `entry.rule.table`:
build the genome **from the verified entry alone** (sites from `entry.sites`, per-site alt
copies derived from `rule.input_alleles`: `counts: "alt"` -> copies = counter value,
`counts: "ref"` -> copies = `2 - value`; 1 -> `0/1`, 2 -> `1/1`, 0 -> no row), against the
shipped panel, `wgs=True`, indel evidence satisfied (patch `_INDEL_EVIDENCE_MIN` to 1 and add
one unrelated indel row), population `EUR`; assert the shipped insight's `outcome` sentence
equals the shipped model's sentence for the verified `outcome` key and that key's label is
in the title. Verified id -> shipped id map is fixed in the test
(`lactase_persistence_multi` -> `lactase_persistence`, etc.). Because the genome comes from
the verified file, a wrong coordinate, allele or counter in the shipped panel fails here.
Rows with `outcome_if_ancestry` are run for each listed population and for `unknown`
(population not resolvable) and for `EUR`. Sum rules (`R`, `n`): the verified string value
`">=2"` (MC1R `R`, lactase `n`) is read as "2 or more". A summed counter at value 0 is
no rows at any of its sites; at value 1 it is a het row at each of its sites in turn (5 lactase
cases, 6 MC1R cases, each must give the verified outcome of the `n=1` / `R=1` row); it is
exercised at value 2 by every
placement (each site het; each site hom; every pair of sites het/het) and, for MC1R, also at
one value above 2 (3 copies); it must give the same outcome (`two_R`, `persistent`) at every
exercised value. One row cannot be built from rows alone: TAS2R38 (`p49` 0, `ala262` 2,
`val296` 0) = AAI/AAI has no alt copy at any site, so on WGS it would hit the
`all_sites_assumed` pre-check; for that row only the test adds a `callable_regions` track
confirming the three site positions (`homozygous_reference`), and expects `intermediate`.
Count of rows exercised is asserted (27 + 3 + 3 + 27 + 9 = 69 table rows, plus the placements, including the 5 + 6 value-1 het cases)
so a silently empty loop fails; the TAS2R38 row with the coverage track is one of the 27.

**B. Reference-allele traps (brief item 4).**
- ABO: the reference is O. A WGS genome with indel evidence and no ABO rows -> `O`, with
  `assumed_reference_no_coverage_track`, `assumed_reference_sites` listing all four rsids
  and the not-a-blood-test sentence; a `T>TC` het row at 136132908 alone -> `A`; same genome
  without WGS (not WGS-like, whatever the indel count) -> not determined
  `no_indel_evidence` (step 1 ends the evaluation first, no site is read), never `O`. The
  `not_wgs` reason for a model is tested on models without an indel site: FUT2 or MC1R
  with a missing row on a non-WGS genome -> not determined `not_wgs` unless the called sites
  force the outcome (see D).
- TAS2R38: `ala262` counts the reference allele. Rows at rs713598 and rs10246939 only (both
  hom-alt, none at rs1726866) -> `strong_taster` (PAV/PAV); hom-alt at rs1726866 only ->
  `non_taster` (AVI/AVI); no rows at all on WGS -> not determined `all_sites_assumed`
  (joint guard); with a `callable_regions` track confirming the three sites -> `intermediate`
  (AAI/AAI) with `confirmed_reference_by_coverage`. Joint-guard bypass (pre-check
  "called or confirmed"): on WGS, no rows at rs713598 and rs1726866 (both assumed) and a
  no-call row at rs10246939 -> not determined `all_sites_assumed`, not `intermediate`; the
  same with a `callable_regions` track confirming rs713598 and rs1726866 (not rs10246939)
  -> `intermediate` with `confirmed_reference_by_coverage` and
  `unread_sites_do_not_change_outcome: rs10246939`. The same two cases are run with an
  unexpected-allele row as the third site, and the first case alone with an
  `implausible_reference` third site (`pop_freq` fixture, no coverage track).
- Photic sneeze: no row on WGS -> hom_ref outcome ("Somewhat more likely ..."), caveat
  `assumed_reference_no_coverage_track`; no row on non-WGS -> trait not determined and
  absent (counted in the existing note).

**C. The six ABO conditions of `verification.md` J1 (one test each, plus names in
docstrings).** (1) exact insertion row: `T>TC` matches; `T>TCC`, `TC>T`, `T>TA`, ALT `*`
at 136132908 -> not determined (`unexpected_allele`). (2) indel evidence: WGS-like genome
with SNV rows only -> not determined `no_indel_evidence` with the exact sentence, for both
"no ABO rows" and "ABO SNV rows present"; non-WGS with many indel rows -> same; default
constant value `10_000` asserted. (3) ancestry gate: pattern (1,1,1,0) -> `B` for
`EUR` and `EAS`, `indeterminate` for `AFR` and for population unresolved; the gate does not
touch (2,1,1,0) -> `AB` for `AFR`; `AMR` and `SAS` get `B` with `outside_established_ancestry`.
(4) overlap: an MNV `CC>GT` row at 136131315 (covers 136131315-6), a deletion starting
upstream whose REF spans 136131322, an unexpected ALT at each of the four sites, a no-call
at each site, and conflicting rows -> in each case ABO is not determined and the result is
never `O`; also a `ref_mismatch` row. (5) outcome sentence is shown whole in the insight
(`outcome` equals the panel sentence exactly), ends with the not-a-blood-test line,
the label has the form `Blood group X (predicted)`, and the assumed-reference caveat is
present whenever any site was assumed and absent when all four sites have rows. (6) fixtures
for all 27 table rows (via A), unequal B markers (`b=1,b2=0` and `b=0,b2=1` ->
`indeterminate`), a third allele at each site, and the gate. Plus the 81-tuple enumeration
(every tuple with `b != b2` resolves to `indeterminate`).

**D. Other gates and policy.** Monotone policy: lactase with `rs41380347 1/1` and a
no-call at another site -> `persistent` with `unread_sites_do_not_change_outcome`; lactase
with no persistence allele and one no-call -> not determined `no_call`; MC1R `R=2` from two
called sites plus an unread site -> `two_R`, `R=1` plus an unread site -> not determined;
FUT2 `null=2` plus unread `rs1047781` -> not determined; the same forced lactase
(`persistent`) and MC1R (`two_R`) cases are run twice at the unread site, once with a no-call
row and once with an `unexpected_allele` row (e.g. a wrong ALT or an MNV overlapping the site),
and both must give the forced outcome with `unread_sites_do_not_change_outcome`, while the
unforced counterparts (lactase no persistence allele, MC1R `R=1`) give a non-determination
for both, so a model-wide-non-determination reading fails; each unread-site subset of ABO
and of FUT2 forces no determinate outcome (for `EUR`, `AFR` and unknown ancestry). TAS2R38
forced cases (the verified table enumerated by the test): `rs10246939` unread (no-call row)
with `p49` = 0 and `ala262` = 2 called (both realised by coverage-confirmed reference, or
by called `0/0` rows), and `rs713598` unread with `ala262` = 2 and `val296` = 0 -> in both
`intermediate` with `unread_sites_do_not_change_outcome: <the unread rsid>`; an
`unusual` forced case (e.g. `rs713598` unread, `ala262` = 0 and `val296` = 1 called) ->
`unusual` (an indeterminate outcome) with the same caveat and `indeterminate_result`.
Envelope parts: a non-determination has `call` null, no `low_confidence_call`, no
assumed/confirmed/unread/ancestry caveat, empty `next`; an indeterminate outcome (ABO
forced to `indeterminate` with one assumed site) carries `call`, the assumed caveats and the
ancestry caveat, and is counted by the assumed-reference note. Non-WGS genome: each model with some sites missing never reports
an assumed-reference result (no `assumed_reference_*` caveat anywhere). A `callable_regions`
track decides missing rows for models as for traits. `implausible_reference` per site
with a `pop_freq` fixture. Indel row classification table (each row of the table in
step 2 has a case).

**E. Loader.** Each reason token of `_validate_model` (listed in the checking order above,
with the tokens of "Model entry": `bad_rule.counter` for a missing or unknown `counter` of
a thresholds / any_allele rule; `bad_rule.outcome` for an unknown-key
`present` / `absent` (or an unknown-key `default`); `bad_rule.default` for a missing or non-string
`default`; `bad_site.<key>` for a missing site key; `bad_counters` for a missing
counter or term key; `bad_rule.rows` for a row missing `when` or `outcome`; `bad_sites` for
a repeated rsid within `sites`; `missing_key` only for a missing top-level key; no token for
sites on different chromosomes, which load) is produced by exactly one mutation and
skips only that model (the rest of the panel and all traits still load and are shown); the
skipped note renders `{id}: {reason}` and `#m<i>` for an id-less model; the ERROR log fires
once per load; duplicates across traits and models (`duplicate_id`, `duplicate_rsid`,
`duplicate_site`, traits win); fatal strings, `schema_version 1` rejected,
`models` not a list; `models` absent works; `_Panel` positional construction still works;
a lookup row with a wrong-length `when` / out-of-range value / duplicate tuple, thresholds
not starting at 0, unknown outcome key, unused outcome all skip the model. A malformed model
never breaks the lens (a `discover(lens='fun')` call with one bad model returns the other
insights and the note).

**F. Lens behaviour.** Models are returned with the same envelope (all fields in "Insight
fields", `genotype`/`rarity` null, `kind`/`source`, `category blood_group` for ABO, `why`
template); indeterminate outcomes and non-determinations are returned, sorted after every
insight with a determinate outcome (including low-confidence and outside-ancestry ones),
carry `indeterminate_result` / the `not_determined_<reason>` caveat, null `self_check`,
and are counted in `total_matches`; envelope parts per kind as defined in "Insight fields
for a model" (a non-determination has null `call`, empty `next`, no assumed/ancestry
caveats); literal `assumed_reference_sites: rs..., rs...` / `unread_sites_do_not_change_outcome:`
strings; the models note's full reason order with every reason present; the models note exact string
and order among notes; the updated count invariant; `min_evidence='A'` withholds B-grade
models and traits identically; trait ordering unchanged when no model is present
(compare against the first-round expectations); `call` is the weakest row and
`low_confidence_call` sorts a model last among those with a determinate outcome; `next` strings resolve (positions
exist); `ref_mismatch` logged once.

**G. Shipped panel guards.** The shipped file loads with `fatal is None`, `skipped == []`,
16 traits and 5 models with the expected ids; no trait shares a site with a model; the
three retired ids exist only as models and `lactase_persistence`, `bitter_taste_ptc`,
`secretor_status_fut2` are not in `traits`; photic sneeze literals (`rs10427255`, chr2
146125523, ref `C`, alt `T`, populations `["EUR"]`, grade B) and that its `hom_ref` outcome
is the "more likely" one (hard-coded, not read from the verified file); every ABO
determinate sentence contains `This is a prediction, not a blood test: never use it for
transfusion or any medical decision.`; the four ABO site coordinates and alleles as
hard-coded literals (`136132908 T>TC`, `136131322 G>T`, `136131315 C>G`, `136131316 C>T`,
chr `9`).

Commands, both zero skips, baseline 425 tests and upload 6/6:
`GENOSCOPE_USAGE_LOG=off <venv>/bin/python -m unittest discover -s tests` and
`GENOSCOPE_REQUIRE_AUTH=0 <venv>/bin/python tests/test_upload.py`.

## `specs/mcp.spec.md`

In the `discover` paragraph, extend the sentence on lens `fun` (the part after "a curated
panel in `mcp_server/traits_panel.json`") to say: the panel (schema version 2) holds
single-SNP traits and multi-site `models` (lookup, summed-threshold and any-allele rules over
named allele counts, exact allele matching including indels, an ancestry gate and an
indel-evidence gate for ABO); a model with no outcome (non-determination) is still returned, after the
results with a determinate outcome, with the reason; reference genotypes are assumed only on whole-genome-like
uploads and flagged. Nothing else in that file changes (S8 owns the rest).

## Error handling and degradation (additions)

| condition | behaviour |
|---|---|
| a model entry malformed | skipped, ERROR log once per load, listed in the skipped note, the rest shown |
| `schema_version != 2` | existing fatal degradation (empty fun lens with note) |
| a model with an indel site on a non-WGS or indel-free upload | returned as not determined, `no_indel_evidence` |
| a model site row that is not exactly the expected REF/ALT | that site becomes unread; the model is a non-determination unless the remaining sites force the outcome under D6 (never for ABO or FUT2); never a default outcome |
| `pop_freq` / `pubmed.sqlite` absent | as first round (no freq guard, no `search_literature`) |
| genome DB absent | existing `NotFound` -> `ErrorOut` |

## Done criteria

1. The shipped panel (delivered by the orchestrator) loads clean: v2, 16 traits, 5 models, no
   skipped entries.
2. Oracle tests pass for all five models (every verified table row), plus the traps, the six
   J1 conditions, the ancestry gate, the indel-evidence gate and the no-call policy.
3. A non-WGS genome never gets an assumed-reference model result; a malformed model is
   skipped with a log line and never breaks the lens.
4. First-round fun-lens behaviour for unchanged traits is unchanged; only the edits listed
   above touch existing tests.
5. Both commands pass with zero skips; `specs/mcp.spec.md` updated; after merge the
   orchestrator copies this spec to `specs/implemented/traits-v2.spec.md`.

## Decisions taken in this spec (objectively better answers)

- Schema version accepts only `2` (a v1 file cannot carry models; keeping a v1 branch would
  need a second test matrix for no user benefit).
- `any_allele` is kept as its own rule type (the brief names it and the lactase entry reads
  as data) even though `thresholds` could express it.
- The `b != b2` and `b + o2 > f` pre-checks are expressed by the lookup `default` and table
  rows instead of extra pre-check types, so the closed pre-check set has one member.
- `_INDEL_EVIDENCE_MIN = 10_000` and `coverage.SPAN_WINDOW = 1000` are named constants
  (a whole genome stores hundreds of thousands of indel rows; an SNV-only or filtered
  upload far fewer; a row starting more than 1 kb upstream of a site is not looked for).
- `genotype` and `rarity` are null for models; the per-site picture is in the caveats and
  `next`.
- Model insight `id` is the model id.

## Open questions

None. D12 asks for no check-ins; every judgement call this feature raised is settled by
`decisions.md` D1 to D10.
