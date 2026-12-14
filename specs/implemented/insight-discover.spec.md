# Spec: `discover` tool + insight envelope

Status: **implemented.** Additive: one new MCP tool (`discover`) and new output models. The
five existing tools, their output models (`Finding`, `RiskFactor`, ...), `INSTRUCTIONS`,
`GoodBasePrompt` and existing tool descriptions are unchanged. Local data only: no
external call, no new build step, no new data file. Touches `mcp_server/tools.py`,
`mcp_server/schemas.py`, a new `tests/test_discover.py`, and (after implementation)
`specs/mcp.spec.md` §8. Builds on [[evidence-tier]], [[ancestry-frequencies]],
[[prs-scoring]], [[response-size-limit]], [[usage-logging]]. Relates to
`specs/backlog/genotype-confidence.spec.md` (see "Call confidence").

## Goal

Let an agent find interesting, valuable and well-supported facts about the user's genome
without already knowing what to ask. `discover` returns a short, ranked list (default 5)
of "insights" in one shared envelope, whatever the source (SNPedia genotype, SNPedia
genoset, PGS Catalog polygenic score). Each insight says why it is notable, how rare it is
in the user's ancestry, how well supported it is (and exactly what that grade rests on),
how trustworthy the underlying call is, and what to call next. The product target is three
to five well-chosen findings, "entertaining and interesting, as well as proven in science".

## Non-goals

Each is a later, separate feature: a curated fun-traits panel / `fun` lens; pharmacogenomic
star alleles; ClinVar / carrier status; haplogroups; dbSNP or gnomAD frequencies (dbSNP
`FREQ` is not ingested and its allele mapping is lost on split multi-allelic records, so
rarity is limited to rsIDs with SNPedia HapMap frequencies in `pop_freq`); a general
best-per-trait collapse option on `polygenic_scores`; rewriting `INSTRUCTIONS`,
`GoodBasePrompt` or existing tool descriptions; changing `requirements.txt` or any MCP SDK
2.x work; adding `dp`/`gq` to the existing `Finding` model or `min_dp`/`pass_only` filters
to `query_findings`; new prompts or resources.

## Current behaviour (grounded)

- Five tools in `mcp_server/tools.py`, each `@mcp.tool()` over `@tool_guard`, blocking
  SQLite work via `asyncio.to_thread`, errors via `GenoscopeError` -> `ErrorOut`
  (`tool_guard`, tools.py:109). List outputs subclass `Capped` with `LIST_FIELD`
  (schemas.py:21); `_cap_response` sheds trailing items and sets `truncated`/`truncation`.
  `usage.record` already reads `total_matches`/`LIST_FIELD` generically (usage.py:79).
- The only browse path is `query_findings(min_magnitude=3, order_by='magnitude_desc')`.
  `_query_findings` (tools.py:1083) builds one `Finding(type='snpedia')` per carried
  genotype by joining `genotype_attrs` to the genome by **position** (`snpedia_loci`),
  strand-aware (`_alleles_match`). It selects `rsid,chrom,pos,ref,alt,gt,filter` from
  `variants` (not `dp`/`gq`), then drops the row. `Finding` has no call-quality fields.
- `_genoset_findings` (tools.py:890) returns firing genosets (`type='genoset'`, id `gsNNN`),
  repute/magnitude from `genoset_attrs`. They have no gene, locus or rarity.
- Rarity: `_attach_population_freq` (tools.py:1050) reads
  `pop_freq(rsid, population, genotype, freq)` (plus strand, 5 superpops) and sets
  `frequency_flag` `rare_in_population` (<0.01) / `absent_in_population` (genotype label not
  recorded for that pop; freq 0). Only when the caller passes `population`.
  `_infer_ancestry` returns `AncestryOut.superpopulation` (None below 20 markers; NotFound
  when `pop_freq` is absent).
- LD clumping: `_assign_clumps(findings, blocks)` stamps `clump_id`/`clump_size` using
  `_load_ld_blocks` (optional `ld_blocks` table; falls back to gene, then a 500 kb window).
  `_collapse_clumps` picks the lead by **magnitude**, which is wrong for lenses that rank
  by something else, so `discover` reuses `_assign_clumps` only.
- Evidence: `_findings_pmids(sn, rsids)` maps rsid -> PMIDs cited by the SNPedia page;
  `_attach_genoset_content` does the same for genosets. `pubmed.sqlite` `articles` has
  `evidence_tier` (1..4) and `retracted` once `build_pubtypes.py` has run; the corpus is
  per-genome and may not hold every cited PMID. `prs_scores` has no validation metric
  (no AUC / R^2).
- PRS: `_polygenic_scores(topics, score_id, trait, min_coverage, population, order_by,
  limit, offset)` returns `RiskFactor`s (raw_score, coverage, percentile,
  reference_population, ancestry_flag, caveats). Several scores per trait; no collapse.
  It raises `GenoscopeError` when scores are not precomputed for the served catalog.
- The genome `variants` table has `dp`, `gq`, `qual`, `filter`. Ingest PASS-filters, so
  `filter` is `PASS` for every stored row.

## Design

### 1. Insight envelope (`mcp_server/schemas.py`)

New models; no existing model changes.

```python
class Rarity(BaseModel):
    population: str                  # EUR/EAS/AFR/SAS/AMR
    genotype_freq: float | None      # 0..1; null for PRS
    phrase: str                      # deterministic, see "Rarity phrase"

class Evidence(BaseModel):
    grade: str | None                # "A".."D"; null only when tier data is unavailable
    basis: str                       # exactly what the grade rests on
    pmids: list[str] = []            # non-retracted cited PMIDs present in the local corpus
                                     # (the papers the grade rests on); [] when grade=None

class CallQuality(BaseModel):        # genotype insights only
    dp: int | None; gq: int | None; filter: str | None
    low_confidence: bool

class Insight(BaseModel):
    id: str                          # rsid | gsNNN | PGS score id
    kind: str                        # "genotype" | "genoset" | "polygenic_score"
    source: str                      # "snpedia" | "pgs_catalog"
    title: str
    why: str                         # deterministic one-liner: why this surfaced under the lens
    gene: str | None = None
    genotype: str | None = None      # SNPedia "(A;G)" form; null for genoset/PRS
    direction: str | None = None     # "good" | "bad" | "unknown"; null for PRS
    magnitude: float | None = None   # SNPedia magnitude
    percentile: float | None = None  # PRS
    raw_score: float | None = None   # PRS
    rarity: Rarity | None = None
    evidence: Evidence
    call: CallQuality | None = None  # null for genoset and PRS (not assessed)
    caveats: list[str] = []
    clump_size: int = 1
    next: list[str] = []             # drill-down calls, as strings
    def by_id_hint(self) -> str | None: return self.next[0] if self.next else None

class BaseRate(BaseModel):           # polygenic_extremes only
    traits_evaluated: int; traits_in_tails: int
    expected_in_tails: float; tail_percent: float; statement: str

class DiscoverOut(Capped):
    LIST_FIELD: ClassVar[str | None] = "insights"
    total_matches: int               # eligible insights after clumping/collapse, before paging
    lens: str
    population: str | None           # population actually used for rarity / PRS reference
    population_source: str | None    # "caller" | "inferred" | None
    min_evidence: str
    withheld_below_evidence: int     # lens-eligible but graded below min_evidence (never silent)
    insights: list[Insight]
    base_rate: BaseRate | None = None
    notes: list[str] = []            # degradations and shortfall explanations (Rule 11)
```

`content` (wikitext/abstract) is never in the envelope. Drill-down is `next`.

**`Evidence.pmids` (decided).** Exactly the cited PMIDs that are (a) present in the local
`pubmed.sqlite` corpus and (b) not retracted, ordered by `evidence_tier` desc then numeric
PMID asc. Cited PMIDs that are not in the corpus, and retracted ones, are excluded from
`pmids` and only counted in `basis`. When `grade=None` (tier data unavailable, §4
Degradation) `pmids=[]`, because corpus membership cannot be established.

`next` values (same style as `by_id_hint()`): genotype `query_findings(rsid='rs…')`;
genoset `query_findings(keyword=…)` is not by-id, so a genoset's only `next` entry is the
`search_literature` one below (empty list when none); PRS `polygenic_scores(score_id='PGS…')`.
**Population in drill-downs (decided).** When `DiscoverOut.population` is set, the genotype
entry is `query_findings(rsid='rs…', population='XXX')` (so `population_geno_freq` reproduces
the insight's rarity) and the PRS entries (`score_id=` and `trait=`) include
`population='XXX'` (so the drill-down percentile equals the insight's: `_polygenic_scores`
with `population=None` picks the most-populated panel, tools.py:1690-1695, which differs
from the resolved population whenever a score has more than one panel). When
`DiscoverOut.population` is None the `population=` argument is omitted from all of them.
A genotype or genoset adds `search_literature(pmid='…')` using `pmids[0]` (the
highest-tier, non-retracted cited PMID present in the corpus; ties broken by lowest numeric
PMID). `search_literature(pmid=…)` raises NotFound for a PMID outside the local mirror
(`_fetch_article`, tools.py:1313), so that entry is **omitted** when `pmids` is empty
(none cited, none in the corpus, all retracted, or `pubmed.sqlite` absent). Every emitted
`next` string must resolve (verification item 13).

**Title and why (deterministic; `{mag}` and percentiles formatted with `:g`).**

- Genotype `title`: `"{gene} {genotype}: {summary}"`. Fallbacks, in order: `gene` null ->
  `rsid` replaces `{gene}`; `summary` null or empty -> `"{gene} {genotype}"` (no colon). So
  `ACTN3 (C;T): increased sprint performance`, `rs1815739 (C;T): ...`, `ACTN3 (C;T)`.
- Genoset `title`: its SNPedia `summary`; when null or empty, the id (`gs123`).
- PRS `title`: §8.6.
- `why`, by lens (the lens that surfaced the item; same text on every page):
  - `surprising`: `"Rare in {POP} ancestry ({rarity.phrase}); SNPedia magnitude {mag}."`
  - `good_news`: `"SNPedia rates this {genotype|genotype combination} Good (magnitude {mag})."`
    (`genotype` for kind genotype, `genotype combination` for genoset)
  - `risks`: same with `Bad`.
  - `polygenic_extremes`: `"In the {top|bottom} {x}% of {reference_population} reference
    individuals for this score (percentile {p})."` with top and x = 100-p when p >= 50,
    bottom and x = p otherwise. **Boundary output.** `_prs_percentile` is `bisect_right`/n
    rounded to 1 decimal (tools.py:1487-1492), so p=100.0 and p=0.0 are common and every other
    p lies in 0.1..99.9. **Boundary rendering is keyed on one condition, with no numeric
    clamp:** when p <= 0 or p >= 100, x is rendered `<0.1`; otherwise x = 100-p (p >= 50) or p,
    computed as `Decimal(str(p))` arithmetic (never float subtraction, since `100 - 99.9` is
    0.0999999... in float) and formatted with `:g`, giving `0.1` for p=99.9 and p=0.1.
    **Artifact sentence.** Under the same condition (p <= 0 or
    p >= 100, the `outside_reference_range` caveat, §8.6) the exact sentence `" A value
    beyond every reference individual can also indicate a scoring artifact."` (leading
    space) is appended to the string above. So p=100 -> `"In the top <0.1% of EUR reference
    individuals for this score (percentile 100). A value beyond every reference individual
    can also indicate a scoring artifact."`; p=0 -> `"In the bottom <0.1% of EUR reference
    individuals for this score (percentile 0). A value beyond every reference individual can
    also indicate a scoring artifact."`; p=99.9 -> `"In the top 0.1% of EUR reference
    individuals for this score (percentile 99.9)."` (p is inside 0 < p < 100; x = 0.1; no
    artifact sentence). Never `top 0%` / `bottom 0%`.

**`direction` mapping (genotype and genoset insights, every lens).** Case-insensitive,
whitespace-stripped `repute`: `good` -> `"good"`, `bad` -> `"bad"`; anything else, including
null and empty, -> `"unknown"`. `surprising` passes no repute filter, so arbitrary stored
values reach it and take this mapping. PRS insights: `direction=None`.

### 2. Tool signature

```python
@mcp.tool()
@tool_guard
async def discover(lens: str = "surprising", min_evidence: str = "B",
                   population: str | None = None, limit: int = 5,
                   offset: int = 0) -> DiscoverOut | ErrorOut
```

Validation (raise `GenoscopeError`, so the guard returns `ErrorOut`): `lens` not in
{surprising, good_news, risks, polygenic_extremes}; `min_evidence` not in A/B/C/D
(case-insensitive, normalised upper); `population` not in `_SUPERPOPS` (normalised upper).
`limit` clamped to 1.._DISCOVER_LIMIT_MAX (25) (smaller than other tools on purpose). `offset`
is **not** validated: it is clamped with `max(0, int(offset))` like the existing tools
(tools.py:463, 1751), never rejected.
Work runs in one `asyncio.to_thread(_discover, ...)`.

### 3. Population and rarity

1. `population` given: use it; `population_source="caller"`.
2. Not given: call `_infer_ancestry()`; if `superpopulation` is set use it
   (`"inferred"`, and add a note naming the inferred population and its `confidence`). If
   inference raises `GenoscopeError` (e.g. no `pop_freq`) or returns None, `population=None`,
   `population_source=None`, every **genotype** `rarity` is null, and `notes` says so. Rarity is
   never invented. This statement is scoped to genotype insights: `polygenic_extremes` PRS
   rarity comes from each score's own `reference_population` (§8.6), which `_polygenic_scores`
   still sets when called with `population=None` (most-populated panel, tools.py:1693). In
   that state `polygenic_extremes` returns PRS insights **with** `rarity` present,
   `DiscoverOut.population=None`, `population_source=None`, and a note `"population could
   not be inferred; percentiles and rarity use each score's most-populated reference panel"`.
   **Caller-supplied population but `pop_freq` absent.** Detect with `_has_table(sn,
   'pop_freq')` (on the same connection used for rarity), before computing rarity, for
   every lens. When absent, whatever the source of `population`: every genotype `rarity` is
   null; `population` and `population_source` keep the caller's / inferred value when one
   was resolved (`"EUR"`, `"caller"`; inference itself cannot succeed without the table, so
   in practice only `"caller"`); and `notes` gets `"population frequency table (pop_freq) is
   not built; genotype rarity is unavailable"`. `surprising` then returns 0 insights and
   its zero-result note is this missing-table note, **not** the `no carried genotype with
   magnitude >= 1 and a population frequency below 5%` text (which would misstate the
   cause). `good_news`, `risks` and `polygenic_extremes` are otherwise unaffected (PRS
   rarity comes from the PRS tables).
3. Rarity for a genotype insight = `pop_freq` frequency of the user's plus-strand genotype
   (the `pop_freq` query used by `_attach_population_freq`, keyed by the SNPedia rsID).
   The plus-strand genotype is derived from the **same position-matched genome row**
   `_carried_genotypes` returns for the finding: `";".join(sorted(a.upper() for a in
   _gt_alleles(row["gt"], row["ref"], row["alt"])))`. `_user_plus_genotypes` (which looks
   the genome up by rsID, tools.py:984) is deliberately **not** used, so a finding whose
   genome row carries a different rsID (ACTN3 rs1815739 vs rs1857733425) still gets rarity,
   and `rarity`, `dp`, `gq` and `filter` all come from one row. When several genome rows
   sit at one site, the authoritative row is the first allele-matching one, exactly as the
   existing `break` in `_query_findings` selects it. No `pop_freq` rows at all for the rsid in this population -> `rarity=None`, **no** caveat
   (the rsid is simply not covered; confirmed). Rows exist for the rsid but the user's genotype
   label has **freq <= 0**, whether the label is missing from the rows or stored as `0.0`
   (`build_pop_freq.py` writes a row for every HapMap genotype label, including freq 0.0, so
   both states are real and common) -> `rarity=None` and caveat
   `genotype_not_in_population_table`. This mirrors `af = gmap.get(g, 0.0); af <= 0` in
   `_attach_population_freq` (tools.py:1075-1077). Such a genotype is **not** treated as rare,
   because HapMap sparsity cannot be told apart from true absence. `_rarity_phrase` is never
   called with freq <= 0 (no division by zero), and `surprising` (which requires `0 < freq`)
   never returns such an item.
4. **Rarity phrase** (pure function, unit-tested; all rounding is half-up, i.e. `Decimal`
   `ROUND_HALF_UP`, never Python's banker's `round`). Frequencies and percentiles are SQLite
   REAL floats, so every value is converted with `Decimal(str(value))` (shortest repr)
   **before** any arithmetic or rounding, for both N and P and for the PRS percentile;
   never `Decimal(float)` (`Decimal(0.08)` is 0.0800000000000000016..., so 1/freq = 12.4999...
   would round to 12, whereas `Decimal(str(0.08))` gives exactly 12.5 -> 13 under 2 s.f.).
   N is rendered as plain digits with no thousands separator (`1 in 1000`, `1 in 2700`).
   freq < 0.1 -> `about 1 in N people of
   {POP} ancestry`, N = 1/freq rounded half-up to 2 significant figures (N > 10 here, so at
   least integer precision: 1 in 40, 1 in 130, 1 in 270); freq >= 0.1 -> `about P% of people
   of {POP} ancestry`, P = freq*100 rounded half-up to an integer (0.1 -> 10%, 0.125 -> 13%,
   0.4 -> 40%). The 0.1 switch keeps `N` from needing fractional values (no `1 in 2.5`).
   PRS: percentile p rounded half-up to an integer q; q >= 50 -> `higher than about q% of
   {POP} reference individuals`, else `lower than about (100-q)% of {POP} reference
   individuals`, using the score's `reference_population`. So p=0 -> `lower than about 100%
   of ...`, p=50 -> `higher than about 50% of ...`, p=100 -> `higher than about 100% of ...`.
5. If the insight's population differs from the one used (PRS `ancestry_flag ==
   reference_population_mismatch`), add caveat `reference_population_mismatch`.
6. Only the lens-eligible set needs rarity (`surprising` needs it for everything carried).

### 4. Evidence grade (v1 proxy; field shape is stable for a later claim-level upgrade)

The grade is a **proxy for how well the claim is supported**, derived from local data only,
and `basis` always says so. It is not a claim-level grade (no ClinVar stars, CPIC level,
or replication count exists in the server).

**Genotype and genoset** (A..D). PMIDs = the SNPedia page's cited PMIDs
(genotypes: `_findings_pmids`; genosets: see "Genoset citations" below). Look each up in `pubmed.sqlite`
`articles(pmid, evidence_tier, retracted)`; retracted papers are excluded from the grade
and counted in `basis`. Grade by the **maximum** `evidence_tier` among the non-retracted
cited PMIDs found in the corpus. **NULL handling** (`build_pubtypes.py` adds both columns by
`ALTER TABLE`, so a row added after the build has NULLs while the columns exist, and the
`_has_columns` degradation below does not trigger): a NULL `evidence_tier` counts as tier 1
(the table's "untyped papers", grade C) for both the maximum and the `pmids` ordering; a NULL
`retracted` counts as not retracted. Code must coerce before comparing so None is never
compared with int.

| grade | rule |
|---|---|
| A | max tier 4 (cites a meta-analysis / systematic review / practice guideline) |
| B | max tier 3 (cites a primary controlled / comparative study) |
| C | max tier 1-2 (cites only reviews, case reports, or untyped papers) |
| D | no usable cited paper: page cites none, or none are in the local corpus |

**Genoset citations (decided).** The genoset counterpart of `_findings_pmids` is
`_attach_genoset_content` (tools.py:944), which also loads page wikitext into
`Finding.content` and silently leaves `pmids=None` when `snpedia_references` /
`snpedia_pages` is missing. `discover` calls it **as is** on the genoset `Finding`s (no new
query, no refactor) and discards `content`; `content` never reaches the envelope. Because
`pmids=None` is indistinguishable from "cites nothing", the citation-tables degradation
below is detected for genosets **before** the call with `_has_table(sn, 'snpedia_pages')`
and `_has_table(sn, 'snpedia_references')` (same connection style as for genotypes); when
either is absent the call is skipped and genosets get grade null with the "citation tables
unavailable" basis, never grade D with `cites no papers`.

**Genotype/genoset `basis` template** (exact). Let N = distinct cited PMIDs, M = those found
in the corpus (retracted included), R = those of M with `retracted` true, U = M - R (usable).
Plural: `paper` when N = 1, else `papers`.

1. N = 0: `"cites no papers"`.
2. N > 0, M = 0: `"cites {N} paper(s); none in local corpus"`.
3. N > 0, M > 0: `"cites {N} paper(s); {M} in local corpus"`, then, only when R > 0,
   `" ({R} retracted, excluded)"`, then either `", none usable"` (U = 0, grade D) or
   `", best is {label} (tier {t})"` (U > 0; t = max tier over the U usable papers, NULL as 1).

| tier t | label |
|---|---|
| 4 | `a meta-analysis, systematic review or guideline` |
| 3 | `a controlled or comparative study` |
| 2 | `a review or case report` |
| 1 | `an untyped paper` |

Examples: `"cites 6 papers; 5 in local corpus, best is a meta-analysis, systematic review or
guideline (tier 4)"`; `"cites 3 papers; none in local corpus"`; `"cites no papers"`;
`"cites 2 papers; 2 in local corpus (2 retracted, excluded), none usable"` (retracted-only,
grade D); `"cites 4 papers; 3 in local corpus (1 retracted, excluded), best is a review or case
report (tier 2)"`. The proxy's known limit is
stated in the tool description: a cited paper's design says nothing about whether it
tested this genotype, and a meta-analysis on the page may concern a neighbouring variant.

**Polygenic score** (B..D, never A). `_polygenic_scores` (tools.py:1686-1708) can attach
`no_reference_distribution`, `low_coverage` (coverage < `_PRS_LOW_COVERAGE` 0.95),
`palindromic` (any scored variant is A/T or C/G, likely for most multi-variant scores) and
`homref_sensitive`, plus `ancestry_flag='reference_population_mismatch'`. §8 step 2 has
already required a percentile (so no `no_reference_distribution`) and dropped
`homref_sensitive`, so only `low_coverage`, `palindromic` and the ancestry flag can reach the
grader. Grade, exhaustively:

| caveats / flag on the kept score | grade |
|---|---|
| none | B |
| `palindromic` alone | B (caveat stays visible on the insight) |
| `ancestry_flag` alone (with or without `palindromic`) | C |
| `low_coverage` (with or without `palindromic`, with or without `ancestry_flag`) | C |
| any caveat string not listed above (future-proofing) | D |

**Consequence for populations without a reference panel.** When the inferred or passed
population has no PRS reference panel (the repo's panel builder is `panel_build_eur.sh`, so
distributions may be EUR-only), `_polygenic_scores` falls back to the most-populated panel and
sets `ancestry_flag='reference_population_mismatch'` on every score, so every score grades C
and default `discover(lens='polygenic_extremes')` returns zero insights with
`withheld_below_evidence` > 0 and the mismatch-specific note defined below in the `min_evidence` paragraph. This follows from the
grade rules and is intended; `min_evidence='C'` returns them with the caveat. Listed in
Caveats.

D is therefore unreachable in v1 and exists so a new `_polygenic_scores` caveat fails closed
under the default `min_evidence='B'` instead of being graded B silently. See the
decision on `palindromic` (B). Capped at B because `prs_scores` stores no
validation metric. **PRS `basis` template** (exact): `"published PGS Catalog score; coverage
{coverage:.2f}; no validation metric stored"` followed by one clause per cause, in this order,
each introduced by `"; "`: `low_coverage` -> `"low coverage (below 0.95)"`;
`reference_population_mismatch` -> `"reference population mismatch (genome population differs
from the reference panel used)"`; any unlisted caveat string (grade D) -> `"unrecognised
caveat '{caveat}' (graded D, fail closed)"` (one clause per such caveat, in input order).
`palindromic` adds no clause (it is already a visible caveat). Examples: B `"published PGS
Catalog score; coverage 0.97; no validation metric stored"`; C `"...; coverage 0.91; no
validation metric stored; low coverage (below 0.95)"`; C `"...; coverage 0.98; no validation
metric stored; reference population mismatch (genome population differs from the reference
panel used)"`; D `"...; coverage 0.98; no validation metric stored; unrecognised caveat
'foo' (graded D, fail closed)"`. `pmids` = [] in v1 (PGS publication PMIDs are not carried in the tables
`_polygenic_scores` reads).

**Degradation.** Detection is exact: `connect_ro('pubmed')` raising `NotFound` (file absent)
is caught, not propagated as `ErrorOut`, and the degraded state also holds unless
`_has_columns(pm, 'articles', 'evidence_tier', 'retracted')` is true (both columns, as at
tools.py:698), so a DB with `evidence_tier` but no `retracted` column never raises
`OperationalError`. If `pubmed.sqlite` or those columns are unavailable, genotype and
genoset insights get `grade=None`, `basis="evidence tiers unavailable (pubmed.sqlite /
evidence_tier not built)"`, `min_evidence` is **not applied** to them, and `notes` says
so. (Rule 11: a missing source degrades and says so; it neither crashes nor silently
filters everything out.) The same applies when `snpedia_references` / `snpedia_pages` are
absent: `_findings_pmids` then returns `{}` (tools.py:553), which would otherwise grade every
genotype D with the false basis "cites no papers". In that case genotype and genoset insights
get `grade=None`, `basis="citation tables unavailable (snpedia_references / snpedia_pages
not built)"`, `pmids=[]`, `min_evidence` is not applied, and `notes` names the missing
citation tables. Detect it by `_has_table`, not by an empty result.

**`min_evidence`** keeps insights with grade >= the given letter (A > B > C > D). Insights
below it are counted in `withheld_below_evidence` and, when that count is non-zero and the
page is short (`len(insights) < limit`; `offset` is irrelevant because a short page means
the eligible list is exhausted; this applies unchanged to an out-of-range page, where
`len(insights)=0`), `notes` gets e.g. `"3 more candidates graded below B were withheld; pass
min_evidence='C' to include them"`. A default call that returns nothing must say why. For
`polygenic_extremes`, `_polygenic_scores` decides the mismatch per score (`population in
sd`), so the withheld in-tail traits can be a mix. Let W = all withheld in-tail traits and
Wm = those whose kept score carries `ancestry_flag=reference_population_mismatch`. When Wm
is non-empty, `notes` gets `"{Wm} of the {W} in-tail traits graded below {min_evidence} have
a reference population mismatch (the genome's population ({XXX}) has no reference panel for
those scores); pass min_evidence='C' to include them"`, where `{XXX}` is
`DiscoverOut.population`. The generic note
(`"{n} more candidates graded below {min_evidence} were withheld; pass min_evidence='C' to
include them"`) is emitted as well with `n = W - Wm` when `W - Wm > 0`, and not emitted when
every withheld trait is a mismatch one. Both follow the short-page condition above. The
wording avoids claiming the population has no panel at all, since only some scores may lack it.

**Amended by claim-evidence D30:** the grade named in both notes is the NEXT LOWER grade than `min_evidence` (`A` gives `'B'`, `B` gives `'C'`, `C` gives `'D'`), not a hard-coded `'C'`. At `min_evidence='A'` the hard-coded form skipped `'B'` entirely, and at `'C'` it suggested the bar the caller had already passed.

**Grade as a sort key.** Grade maps to A=0, B=1, C=2, D=3, null=4 (ascending = best first).
Null grades only occur in the degraded case, where every genotype/genoset is null, so the
component is constant and ordering falls through to the next key. `withheld_below_evidence`
is defined per lens in §7/§8.

### 5. Call confidence (genotype insights)

`CallQuality` comes from the genome row that produced the match: `dp`, `gq`, `filter`.
`low_confidence = (filter not in (None, "PASS")) or (dp is not None and dp < 10) or (gq is
not None and gq < 20)`, thresholds as module constants `_DP_MIN=10`, `_GQ_MIN=20` in
tools.py (the values proposed in `genotype-confidence.spec.md`). `None` dp/gq mean unknown,
not high quality: `low_confidence` stays False and the nulls stay visible. A low-confidence
insight gets caveat `low_confidence_call`. `filter` is always `PASS` on stored rows; it is
returned anyway so the field means the same thing if ingest ever stores non-PASS rows.
If the genome `variants` table lacks `dp`/`gq` (`_has_columns`), those fields are null.

**Relation to `genotype-confidence.spec.md`:** `discover` implements the `dp`/`gq`/`filter`
/`low_confidence` design **for its own envelope only**. That backlog spec (adding the fields
and `min_dp`/`pass_only` to `Finding`/`query_findings`) stays in `backlog/`, unbuilt,
and unaffected; if it is later built, it should reuse the same `_DP_MIN`/`_GQ_MIN` constants
and the low-confidence predicate introduced here. Update its status line only to say
`discover` carries the same signal.

### 6. Shared candidate helper (the one touch on existing code)

`discover` needs carried SNPedia genotypes **with** their genome row (for dp/gq), but must
not pay `query_findings`' wikitext attachment and must not change its output. Extract the
block of `_query_findings` that builds `carried` (genome-by-position join, allele match)
into `_carried_genotypes(rsid, gene, chrom, min_mag, max_mag, repute)` returning
`(pairs, blocks, n_candidates)` where `pairs` is `[(Finding, genome_row), ...]`, `blocks`
the LD blocks and `n_candidates` the number of `genotype_attrs` candidate rows before the
genome join. `_query_findings` calls it and uses `[f for f, _ in pairs]`. The genome column
list gains `dp,gq` (guarded by `_has_columns`). Two behaviours the extraction must preserve,
checkable beyond "tests pass":

1. **Early return.** `_query_findings` today returns `FindingsOut(total_matches=0,
   findings=[], clumped=clump)` when the candidate set is empty, *before* genosets are
   added (tools.py:1113). The helper returns `([], blocks, 0)` in that case and
   `_query_findings` keeps the early return keyed on `n_candidates == 0` (not on empty
   `pairs`: candidates that match no genome row still fall through to genoset/pmid
   handling as today). A test with a filter matching no `genotype_attrs` row but a firing
   genoset asserts the response is still empty.
2. **`kw_snpedia`.** The keyword is not a helper parameter (candidates are deliberately
   filtered *without* it). `_query_findings` computes `kw_snpedia =
   _snpedia_keyword_rsids(sn, keyword) if _terms(keyword) else None` itself on its own
   short `connect_ro("snpedia")` after the helper returns, so the result is identical.

Behaviour-preserving is then verified by: every existing `test_tools.py` case passing
unmodified, plus the two targeted tests above (verification item 1). `Finding` gains no
field.

### 7. Lenses and ranking (all deterministic code; the model narrates, it does not rank)

Pipeline for the three genotype/genoset lenses (`polygenic_extremes` has its own order in
§8): build candidates, grade evidence, drop below `min_evidence` (counting them in
`withheld_below_evidence`), clump, rank, page. For these lenses `withheld_below_evidence` =
lens-eligible candidates graded below `min_evidence` (counted before clumping). Every
ordering key ends in `id` so offset paging is stable.
`low_confidence` calls sort **after** all confident ones in every lens (first key
component), and still appear when the page has room.

Constants (module level in tools.py, final names): `_DISCOVER_RARE_FREQ=0.05`,
`_DISCOVER_MIN_MAGNITUDE=1.0` (genotype/genoset floor so magnitude-0 trivia never leads),
`_DISCOVER_TAIL_PERCENT=5.0`, `_DISCOVER_LIMIT_MAX=25`. `_DP_MIN` / `_GQ_MIN` (§5) keep their
unprefixed names because the backlog confidence spec may reuse them.

| lens | candidates | order (after low_confidence last) |
|---|---|---|
| `surprising` | genotype insights, magnitude >= `_DISCOVER_MIN_MAGNITUDE`, rarity present and `0 < freq < _DISCOVER_RARE_FREQ` | `freq` asc, grade (A first), magnitude desc, id |
| `good_news` | genotype + genoset, repute `Good`, magnitude >= `_DISCOVER_MIN_MAGNITUDE` | grade, magnitude desc, id |
| `risks` | genotype + genoset, repute `Bad`, magnitude >= `_DISCOVER_MIN_MAGNITUDE` | magnitude desc, grade, id |
| `polygenic_extremes` | PRS, see §8 | tail distance `abs(percentile-50)` desc, grade, id |

**Repute matching (decided).** `discover` passes the literal strings `'Good'` / `'Bad'` to
both `_carried_genotypes` (exact SQL `g.repute=?`, as `query_findings` does) and
`_genoset_findings` (which lowercases both sides, tools.py:933). SNPedia stores these
capitalised, so both paths select the same rows; `discover` does not post-filter in Python.

`surprising` is genotype-only (genosets span several genotypes and have no single rarity).
If no population is available (§3.2), `surprising` returns zero insights and `notes` states
that rarity could not be computed; it does not fall back to magnitude order silently.

**Genosets and their member genotypes** can both appear (a firing genoset often restates
its constituent genotypes). v1 does not de-duplicate them; the genoset's `title` comes from
its own SNPedia summary and is distinct from the genotype's. Noted as a known overlap.

**Clumping.** After eligibility, run `_assign_clumps` over the genotype `Finding`s (reusing
`_load_ld_blocks` via the helper), then keep **one lead per `clump_id`: the first by the
lens ordering above** (not `_collapse_clumps`, which leads by magnitude). The lead carries
`clump_size` and, when > 1, caveat `correlated_with_{n-1}_other_findings` so the model does
not present them as independent. Genosets and PRS are not clumped.

**Paging.** `total_matches` = eligible leads before `offset`/`limit`; `insights` =
`ordered[offset:offset+limit]`.

### 8. `polygenic_extremes`

1. `scores = _polygenic_scores(None, None, None, 0.9, population, "coverage_desc",
   limit=10**9, offset=0)` (reuse; no refactor). `population` is the §3 result, so
   percentiles use the user's reference panel when it exists. A `GenoscopeError` here
   (missing `prs.db` / not precomputed) propagates as the tool's `ErrorOut` because the user
   explicitly asked for this lens (fail loud); it is not swallowed.
2. Keep scores with a percentile; drop `homref_sensitive` ones (extreme-by-artifact) and
   count them in a note.
3. **Collapse duplicates per trait *before* testing tails, with the choice of sibling not
   depending on the percentile** (so we do not cherry-pick the most extreme sibling). One
   exception: step 2 has already dropped `homref_sensitive` scores, which tools.py:1706-1708
   attaches only at percentile >= 99 or <= 1, so the dropped scores were all extreme. That
   removes tail observations selectively and can change which sibling represents a trait;
   `traits_in_tails` is therefore slightly biased low relative to `expected_in_tails`, and the
   base-rate comparison is slightly conservative (Caveats). The homref-dropped note says so. Trait key: split
   `trait_efo` on `,`, strip, upper-case, drop empties, sort, and join with `,` (the full
   sorted id set); if that is empty, the lower-cased, stripped `trait_reported`. Two scores
   sharing one EFO id but not the whole set are **different traits** (conservative: never
   merges distinct traits; costs a slightly higher `traits_evaluated`). Scores with neither
   field are each their own trait. Within a trait keep the score ordered by grade (B before
   C), `coverage` desc, `score_id`; so the §4 PRS grade is computed for **every**
   percentile-bearing score before collapse. The kept score carries caveat
   `n_other_scores_for_this_trait=K` when K > 0 and `next` also lists a
   `polygenic_scores(trait='…')` entry. **Value of `trait=`:** `_prs_candidates`
   (tools.py:1500-1507) matches `trait` as ONE exact comma-delimited token of the raw
   `trait_efo` or as a case-insensitive substring of `trait_reported`, so the normalised
   collapse key must not be passed. Use the kept score's `trait_reported` when non-empty
   (string-escaped as a Python literal); otherwise the first id of the sorted id set that is
   an exact token of the kept score's raw `trait_efo`; if neither exists, omit the entry.
   The call is **paged and not guaranteed to contain the kept score on its first page**:
   `polygenic_scores` defaults to `limit=25` ordered `percentile_then_coverage`, the
   `trait_reported` match is a substring match, and a common trait can have far more than 25
   matching scores, so a bottom-tail kept score may sit on a later page. The string is
   emitted without `limit`/`offset`; the caller pages with the returned `total_matches` /
   `offset`. The kept score is guaranteed to be among the `total_matches`, not on page one.
4. Tails: percentile >= `100 - _DISCOVER_TAIL_PERCENT` or <= `_DISCOVER_TAIL_PERCENT`.
5. `base_rate` (always present for this lens, even with zero hits), computed over the
   collapsed traits **before** the `min_evidence` filter so it does not change with that
   filter: `traits_evaluated` = collapsed traits with a percentile, `traits_in_tails` =
   those in a tail, `tail_percent = _DISCOVER_TAIL_PERCENT`, `expected_in_tails =
   traits_evaluated * 2 * _DISCOVER_TAIL_PERCENT / 100`, and `statement`
   `"{k} of {n} traits are in the top/bottom {tail_percent:g}% of the reference
   distribution; about {e:.1f} would be expected for anyone by chance (more if scores are
   correlated). Being extreme on some traits is normal."`.
   **Pipeline order for this lens:** (1) fetch, (2) percentile / `homref_sensitive` filter,
   (2b) grade every percentile-bearing score (needed by step 3), (3) collapse, (4)
   `base_rate` over the collapsed traits, (5) tail test, (6) `min_evidence` filter on in-tail
   traits only (grades already known), (7) rank, (8) page. `withheld_below_evidence`
   for this lens = in-tail collapsed traits graded below `min_evidence` (not all scores
   below it); `total_matches` = in-tail traits at or above it. Each returned PRS insight also carries caveat
   `base_rate_applies`. Scores are correlated, so the expected count is a floor on how
   much extremeness is unremarkable, not a significance test; the statement says so.
6. PRS insights: `direction=None`; `title` = `trait_reported` (fallback `trait_efo`, then
   `score_id`); `magnitude=None`; `percentile`, `raw_score`; rarity via §3.4; caveats =
   the score's own `caveats` + `reference_population_mismatch` when applicable;
   `call=None`. When `percentile <= 0` or `>= 100` (outside the whole reference panel) the
   insight also gets caveat `outside_reference_range` and its `why` states that a value
   beyond every reference individual can also indicate a scoring artifact. Ordering, grade
   and `base_rate` are unchanged by this flag.

### 9. Tool description

Short (target < 1,500 chars, versus 2,500 for `query_findings`). Opens with one "use this
when" line, then 2-3 example calls, then parameters, then the correctness rules repeated
here because `instructions` may be dropped by clients. Required content:

- `Use when the user asks what is interesting, surprising, good or notable about their
  genome and you don't know what to look up.`
- Examples: `discover()`, `discover(lens='good_news')`,
  `discover(lens='polygenic_extremes', min_evidence='C')`.
- Lenses and defaults (`min_evidence='B'`, `limit=5`); population is inferred when omitted.
- Load-bearing rules: the evidence grade is a proxy (what it rests on is in each
  `evidence.basis`); polygenic extremes must be read against `base_rate`; items with
  `low_confidence` or `clump_size>1` are not independent strong facts; informational, not
  medical advice; follow `next` to drill down. Rank order is computed by the server, do
  not re-rank.

### 10. Errors and degradation summary

| situation | behaviour |
|---|---|
| bad `lens` / `min_evidence` / `population` | `ErrorOut` (`GenoscopeError`) listing valid values |
| `pop_freq` absent or ancestry uncertain, no `population` | rarity null, note; `surprising` returns 0 with a note |
| caller `population` given but `pop_freq` absent (`_has_table`) | rarity null, population kept as `"caller"`, note naming the missing table (every lens); `surprising` returns 0 with that note, not the "frequency below 5%" text |
| `pubmed.sqlite` / `evidence_tier` absent | grade null, `min_evidence` not applied, note |
| `snpedia_references` / `snpedia_pages` absent | grade null (not D), `min_evidence` not applied, note naming the missing citation tables |
| `ld_blocks` absent | `_assign_clumps` fallback (gene / 500 kb window), as `query_findings` |
| genome lacks `dp`/`gq` | `call.dp`/`gq` null |
| `prs.db` absent / not precomputed, lens `polygenic_extremes` | `ErrorOut` (fail loud) |
| zero results (`total_matches == 0`) | empty `insights`, `withheld_below_evidence`, and a `notes` entry for the cause: evidence withholding (§4), no population for `surprising` (§7), PRS reference mismatch (§4), missing `pop_freq` (§3.2), or otherwise no lens-eligible candidates: `"no candidates for lens '{lens}': {reason}"` with reason `no carried genotype or genoset rated Good with magnitude >= 1` (`good_news`), same with `Bad` (`risks`), `no carried genotype with magnitude >= 1 and a population frequency below 5%` (`surprising`), `no trait in a tail` (`polygenic_extremes`) |
| empty page, `offset >= total_matches > 0` | empty `insights`; the zero-result cause note (`no candidates for lens ...`) is **not** emitted (not a zero-result case; `total_matches` shows the size). Every other note follows its own rule: the §4 withheld-below-evidence note is emitted when `withheld_below_evidence > 0` (the page is short), and the inferred-population and degradation notes are present as usual, so `notes` need not be empty |
| genome DB absent | `ErrorOut` as for existing tools (`config.connect_ro`) |

## Files in play

- `mcp_server/schemas.py`: `Rarity`, `Evidence`, `CallQuality`, `Insight`, `BaseRate`,
  `DiscoverOut`.
- `mcp_server/tools.py`: `_carried_genotypes` extraction from `_query_findings`;
  `_discover` + helpers (`_rarity_phrase`, `_grade_from_tiers`, `_snpedia_basis`,
  `_grade_prs`, `_lens_key`, `_genotype_title`, `_genoset_title`, `_prs_title`, `_why`);
  the `discover` tool; constants `_DP_MIN`, `_GQ_MIN`, `_DISCOVER_RARE_FREQ`, `_DISCOVER_MIN_MAGNITUDE`,
  `_DISCOVER_TAIL_PERCENT`, `_DISCOVER_LIMIT_MAX`; helpers also `_trait_key`.
- `tests/test_discover.py` (new, self-contained fixtures; also holds the two
  `_carried_genotypes` regression tests of §6, early-return with a firing genoset and the
  `kw_snpedia` split; do **not** edit
  `tests/test_tools.py`, which has an unrelated pending merge).
- After implementation: copy to `specs/implemented/insight-discover.spec.md`; add the tool
  entry to `specs/mcp.spec.md` §8; one-line note on `genotype-confidence.spec.md`.

## Verification

Tests are hermetic over fixture DBs and run the CI way:
`GENOSCOPE_USAGE_LOG=off python -m unittest discover -s tests -v` and
`GENOSCOPE_REQUIRE_AUTH=0 python tests/test_upload.py`. Each test encodes the reason:

1. **Regression guard (why the refactor is safe):** the full existing `test_tools.py` /
   `test_prs.py` suites pass unmodified; `query_findings` output shape has no new fields;
   a filter matching no `genotype_attrs` row still returns `total_matches=0` before
   genosets are added; a `keyword` query returns the same snpedia/pmid split as before
   (`kw_snpedia` computed by the caller).
2. `surprising` ranks by rarity: a rare, well-supported genotype beats a common
   high-magnitude one; a genotype absent from the pop table is not returned as rare; a
   genotype whose `pop_freq` row is stored with freq 0.0 gets `rarity=None` plus
   `genotype_not_in_population_table`, raises no `ZeroDivisionError`, and is not returned by
   `surprising`; an rsid with no `pop_freq` rows at all gets `rarity=None` and no caveat; a
   finding whose genome row has a different rsID than SNPedia's (position match, ACTN3
   style) still gets rarity and appears under `surprising`.
3. Default population: with no `population`, a EUR-leaning fixture genome yields
   `population_source="inferred"`; with `pop_freq` missing, `rarity` is null for all,
   `surprising` returns 0 and `notes` explains (never an invented frequency).
4. Rarity phrase: freq 0.025 -> `about 1 in 40 people of EUR ancestry`; 0.6 -> `about 60%`;
   boundary cases 0.08 -> `about 1 in 13 people ...` (1/0.08 = 12.5 half-up; guards against
   `Decimal(float)`), 0.0037 -> `1 in 270`, a freq giving N >= 1000 (e.g. 0.00037) -> plain
   digits `1 in 2700`, 0.1 -> `about 10%`, 0.099 -> `about 1 in 10 people ...`, 0.4 -> `about
   40%`, 0.125 -> `about 13%` (half-up, not banker's). PRS phrase:
   p=0 -> `lower than about 100% of EUR reference individuals`, p=50 -> `higher than about
   50% ...`, p=100 -> `higher than about 100% ...`.
5. Evidence: meta-analysis-cited -> A; RCT-cited -> B; review only -> C; cites PMIDs none in
   corpus -> D with that `basis`; retracted-only -> D with retraction counted
   (`basis` = the exact retracted-only string in §4); a corpus row with NULL `evidence_tier`
   and NULL `retracted` (columns present) -> graded as tier 1 / not retracted (C, no
   TypeError), sorted last in `pmids`, `basis` ending `best is an untyped paper (tier 1)`;
   `basis` strings asserted exactly per the §4 templates, including the singular `paper`; no
   `evidence_tier` column, or `evidence_tier` present but no `retracted` column, or an absent
   `pubmed.sqlite` file -> degraded with no exception and no `ErrorOut`; grade null, `pmids=[]`, and the filter not applied; absent `snpedia_references`/`snpedia_pages` -> grade null (not D), filter not applied, note names the citation tables (item 17). Also:
   `Evidence.pmids` holds only non-retracted in-corpus PMIDs, ordered tier desc then PMID asc.
   PRS grades: no caveats -> B; `palindromic` alone -> B; `low_coverage` (+/- `palindromic`)
   -> C; `ancestry_flag` alone -> C; a synthetic unknown caveat -> D. PRS `basis` asserted exactly per the §4 template for each of B, both C causes, and D.
6. `min_evidence='B'` default withholds a C-graded item and reports it in
   `withheld_below_evidence` + `notes` (so an empty default is explained).
7. Call confidence: `dp=4` -> `low_confidence=True`, sorted after a `dp=40/gq=99` finding of
   lower rank; `dp=None` -> False with nulls visible.
8. Clumping: three findings in one LD block yield one insight whose lead is the lens's best
   (not merely highest magnitude), with `clump_size=3` and the correlation caveat.
9. `good_news` only repute Good (literal match through both the genotype and genoset
   paths), `risks` only Bad, genosets included; ties break on id and
   offset paging has no overlap/gap.
10. `polygenic_extremes`: several scores for one trait collapse to one chosen
    independently of percentile; `trait_efo` `"B,A"` and `"A, B"` collapse together, `"A,B"`
    and `"A,C"` do not; `base_rate` counts are identical for `min_evidence='B'` and `'D'`
    and `withheld_below_evidence` counts only in-tail traits graded below the filter; a
    palindromic-only multi-variant score is returned under the default call; percentile 0 and percentile 100 scores each carry `outside_reference_range` and the artifact wording in `why`, with unchanged rank, grade and `base_rate`; `homref_sensitive` excluded and counted; `base_rate`
    present with correct `traits_evaluated`/`expected_in_tails`, including the zero-hit
    case; missing precompute -> `ErrorOut`; with a non-panel population (passed
    `population='AFR'` on an EUR-only panel) `insights` is empty, `withheld_below_evidence`
    > 0, `base_rate` is unchanged versus `min_evidence='D'`, and the note names the reference
    population mismatch; with `population=None` and inference failing, PRS insights carry
    `rarity`, `population=None` and the §3.2 note.
11. Plumbing: result is `Capped`-shed with `truncated` set when over `max_response_chars`;
    a `GenoscopeError` returns `ErrorOut`; a `discover` event is written by usage logging;
    the registered tool description contains the "use when" line and the three examples.
12. Envelope has no `content` field; `next` strings match the `by_id_hint` style.
13. `next` resolves: for every emitted `search_literature(pmid=...)` / `query_findings(rsid=
    ...)` / `polygenic_scores(score_id=...)` string, parse and execute it against the
    fixtures and assert no `NotFound`, including the `polygenic_scores(trait='…')` string
    (executed over a multi-id trait, a raw `"B,A"` / `"A, B"` pair, and a trait with only
    `trait_efo`), asserting `total_matches >= K+1` and that the kept score appears when
    paging with `offset` (not necessarily on page one); one fixture trait has more than 25
    matching scores with the kept score deliberately on a later page, asserting the page-one
    result alone may omit it; PRS and genotype drill-downs carry `population='XXX'` exactly
    when `DiscoverOut.population` is set (and omit it when None), and for a fixture score
    with two reference panels the executed `polygenic_scores(score_id=…, population=…)`
    percentile equals the insight's `percentile`; a cited PMID absent from the corpus is never emitted;
    with `pubmed.sqlite` absent no `search_literature` entry appears; tie-break picks the
    lowest numeric PMID among equal-tier ones.
14. Title and why: genotype with gene and summary -> `ACTN3 (C;T): <summary>`; gene null ->
    `rs1815739 (C;T): <summary>`; summary null -> `ACTN3 (C;T)`; both null -> `rs… (C;T)`;
    genoset with and without summary (`gs123`); one exact `why` string per lens (four
    lenses plus genoset variant of good_news/risks); PRS `why` at p=100 and p=0 asserted as the exact full strings of §1 including the
    appended artifact sentence, p=99.9 (`top 0.1%`, not `<0.1`, no artifact sentence) and p=50 (none); `direction` mapping: `Good`/`good ` ->
    good, `Bad` -> bad, `Neutral`/null/empty -> unknown, reachable via `surprising`.
15. Caller `population` with `pop_freq` absent: all genotype `rarity` null,
    `population`/`population_source` = caller's value / `"caller"`, `surprising` returns 0
    with the missing-table note and **not** the `population frequency below 5%` note, and the
    other lenses still return insights with the same note present.
16. Mixed withheld PRS traits: a fixture with both mismatch-graded and `low_coverage`-graded
    in-tail traits withheld asserts both exact notes with counts `Wm` and `W - Wm`; all-
    mismatch asserts only the mismatch note.
17. Degradation without citation tables (genotypes and genosets; a genoset is never graded D
    with `cites no papers` when the tables are absent, and `_attach_genoset_content` is not
    called): with `snpedia_references` absent, genotypes are
    graded null (not D), `basis` names the missing tables, default `min_evidence='B'` still
    returns insights, and `notes` says so (also item 5).
18. No-candidates note: `good_news` on a fixture with no carried Good genotype/genoset
    returns empty `insights`, `total_matches=0`, `withheld_below_evidence=0` and the
    `no candidates for lens` note; `offset` beyond `total_matches` on a non-empty set returns
    empty `insights` and no note containing the string `no candidates for lens` (assert absence of that string, not an empty `notes`); with `withheld_below_evidence>0` the withheld note is still present. `offset=-3` behaves as 0.
19. Short-page note: `withheld_below_evidence>0` with `len(insights)<limit` adds the note
    (also at `offset>0`); a full page does not; null grade sorts last and does not raise.

## Caveats

- The grade is a publication-type proxy; two genotypes with equal grades can differ greatly
  in real support. The field shape (`grade`, `basis`, `pmids`) is stable so claim-level
  data (ClinVar stars, CPIC) can replace the derivation later.
- Rarity covers only rsIDs with SNPedia HapMap frequencies (~28k); superpopulation
  frequencies are means of cohorts; inferred ancestry is approximate and itself reported.
- PRS percentiles are relative to a 1000G panel, not a diagnosis; `base_rate` is a floor,
  not a significance test.
- Scores dropped as `homref_sensitive` were all extreme (percentile >= 99 or <= 1), so
  `traits_in_tails` is slightly biased low versus `expected_in_tails`; the base-rate comparison
  is slightly conservative.
- Genomes whose inferred or passed population has no PRS reference panel get
  `reference_population_mismatch` on every score (grade C), so the default
  `polygenic_extremes` call returns nothing for them until `min_evidence='C'`; the note says
  why. Panels may be EUR-only (`panel_build_eur.sh`).

## Open questions

All earlier open questions are resolved by `decisions.md` (2026-12-10); none remain.

- **MCP SDK bump:** out of scope. `mcp>=1.30,<2` is already committed on `integration`
  (`68d0fd7`) and ships with this feature in one later pull request; this spec does not
  touch `requirements.txt`.
- **v1 evidence grade:** ship the publication-type proxy (A-D) with an honest `basis`; the
  field shape stays stable for later claim-level data.
- **Default `min_evidence`:** `B`. Calibrated on a real genome (see below); `B` never
  returned an empty default for any lens.
- **Ancestry inference:** `discover` infers by default and reports `population_source='inferred'`
  plus a note with the confidence.
- **No PRS panel for the population:** unchanged; mismatch grades C, default
  `polygenic_extremes` returns nothing plus a note naming the reason and `min_evidence='C'`.
- **`palindromic`-only PRS:** grade B; the caveat stays visible and does not lower the grade.
- **Percentile 0 / 100:** flagged, ranking unchanged (see §8 and Verification).

### Calibration (read-only, one genome, `genoscope-rz` deployment; sanity check, not constants)

- Ancestry EUR, confidence 1.0. 1,445 carried findings, 431 with magnitude >= 1; no genoset
  fired, so genoset paths need fixtures. Citation coverage 99.5% of cited PMIDs in corpus;
  grade D comes from pages citing nothing (29 of 431).
- Grades (magnitude >= 1): A 188, B 96, C 118, D 29. A is common (44%), so the proxy-limit
  wording in the tool description and `basis` is load-bearing.
- Candidates per lens: `surprising` 14 (only 370 of 431 have a frequency; B 13); `good_news`
  93 (B 62); `risks` 267 (B 184).
- PRS: 2,051 scores (coverage >= 0.9), 65 `homref_sensitive` dropped, 1,986 collapse to 404
  traits; 44 in 5% tails vs 40.4 expected by chance, so `base_rate` is essential. With
  `palindromic` = B: 40 B, 4 C tail traits. 6 of 404 traits at percentile 0 or 100.
