# Spec: steering v2 (text for the finished surface)

**Current guidance (19 December 2026).** [Original feel, O7, O11, O12 and O14](../original-feel/decisions.md)
supersede this historical draft’s clinical gate, dosing ban, example briefings, length
budgets and associated tests. Answer directly. Separate
observations, assumptions, inferences and unresolved matches. Keep citations,
grade explanations and case-specific limitations. Quote published guidance with
its source and applicable phenotype. Never direct medication changes. Recommend
confirming health or medication decisions with a qualified clinician and appropriate
testing. Each rendered prompt includes the core guidance because clients may skip
initialization. See the [current requirements and tests](../original-feel/spec.md).

The [coverage contract](../mcp.spec.md) also supersedes the draft’s claim that
`no_coverage` means the site was unread. Coverage was insufficient to call the
genotype, which remains unknown. The site may be shallowly covered or unread.
Status alone cannot establish exact depth or exclude the variant. An assumed
reference genotype is a separate inference.

## Historical design

Status: **draft.** Stream S8 of `specs/plans/insight-surface-v2.plan.md`, the last one.
Binding inputs: `brief.md` and `decisions.md` (D1-D8, reflected below). Text only: no
logic, parameter, schema or return-field change (D1).

Files touched:
- `mcp_server/app.py` (`INSTRUCTIONS` only; the subject-line code is not touched)
- `mcp_server/prompts.py`
- docstrings in `mcp_server/tools.py`, `clinical.py`, `pgx.py`, `lineage.py`, `vocabulary.py`
- `skills/genoscope/SKILL.md` and `skills/genoscope/recipes.md` (the skill's own tour file
  repeats the stale default lens; see section 4)
- `specs/mcp.spec.md`
- `tests/test_steering_text.py` (extended; it already exists, see "Current state")
- `tests/test_discover.py` (one assertion removed, section 3.1; no other test file is edited)

Not touched: `~/.claude/skills`, `/home/robert/auth-mcp`, the deployment, any function body.

## Goal

An assistant that has never seen this server should, from the server's own text alone,
start in the right place (`genome_summary`, then `discover`), reach for the cheap tools
before the slow ones, call every tool correctly on the first try, stop at the two opt-in
gates, page when a response is cut, and keep the standing limits (no medical advice, no
dosing, blood group and ancestry are not what they sound like, a missing variant call is
an assumption). The text must be true of the merged code, short enough to be sent every
session, and guarded by tests that fail when it rots.

## Non-goals

- Any behaviour change. If the right sentence would need one, it goes in "Follow-ups",
  not in the code (D1).
- New tools, parameters, fields or renames. Adding `Annotated[..., Field(description=)]`
  to signatures is deferred to a follow-up (D7) because it changes the
  published schema.
- New resources, new lenses, a new evidence scheme.
- Web-search guidance beyond what `GoodBasePrompt` already says.
- Anything in `~/.claude/skills`, auth-mcp or deployment.

## Current state (read from the merged code, not from the stream specs)

- 11 registered tools: `query_variant`, `query_findings`, `infer_ancestry`,
  `search_literature`, `polygenic_scores`, `genome_summary`, `discover`
  (`tools.py`), `clinical_variants` (`clinical.py`), `pharmacogenomics` (`pgx.py`),
  `lineage` (`lineage.py`), `list_vocabulary` (`vocabulary.py`).
- Tool descriptions are the docstrings. Measured docstring lengths (characters, before
  this stream): query_variant 1250, query_findings 1885, infer_ancestry 878,
  search_literature 1439, polygenic_scores 1492, genome_summary 535, discover 1450,
  clinical_variants 1467, pharmacogenomics 1485, lineage 1491, list_vocabulary 828;
  **total 14,200** (measured with the test's own `_norm` over `mcp.list_tools()` descriptions). Several already sit at the 1,500 per-tool test ceiling, so adding
  "failure to expect" text means cutting elsewhere. No parameter carries its own schema
  description; parameters are explained only inside the docstring.
- `INSTRUCTIONS` is 2,092 characters. It names all 11 tools, but only "Further tools:
  pharmacogenomics, clinical_variants (only when asked), lineage, list_vocabulary" for the
  four new ones; it says nothing of the cost of calls, the gates, paging, or the limits on
  dosing, blood group, ancestry wording. It does not list the lenses `highlights` or
  `actionable`.
- `tests/test_steering_text.py` already exists and pins: every `name(...)` call in text is
  a registered tool with real parameter names; `INSTRUCTIONS` names every tool; every
  `lens='x'` is valid; `INSTRUCTIONS` <= **2,100** chars; per-tool description <= 1,500
  (query_findings 1,900); `GoodBasePrompt` <= 3,000; the hard-rule substrings; descriptions
  of the five older tools start "Use when". It has no test for per-parameter docs, the
  limits sentences, or prompt coverage of the new tools.
- Prompts today (9): `genome_overview`, `surprise_me`, `fun_traits`, `good_news`,
  `where_i_stand`, `ancestry_story`, `deep_dive(topic)`, `variant_briefing(rsid)`,
  `GoodBasePrompt`. None names `clinical_variants`, `pharmacogenomics`, `lineage` or
  `list_vocabulary`.
- **Known-stale sentences (read from the merged code; they are corrected by this stream,
  not left to "where Verification finds one"):**
  1. The grade rule "only the `fun` lens grades the claim; elsewhere it is a proxy" appears
     in `app.py::INSTRUCTIONS` ("Lens fun grades the claim; other genotype grades are a
     proxy"), `prompts.py::_HOW_TO_TELL` (beat 3), `prompts.py::_GOOD_BASE_PROMPT`
     ("outside the fun lens say ..., except for polygenic scores", `prompts.py` ~l.201-205),
     `skills/genoscope/SKILL.md` ~l.129-136 (the evidence-section bullets "`fun` lens: a
     curated, claim-level grade" / "`surprising`, `good_news`, `risks`: a proxy ... grade A is
     common under this proxy" / "`polygenic_extremes`: graded B to D ...") and ~l.208-209
     ("Outside the `fun` lens, grade A means ..."). (The phrase "outside the fun lens say"
     occurs only in `prompts.py`, not in SKILL.md.) It is FALSE of the merged code: `mcp_server/tools.py` ~l.2836-2842 defines three
     `evidence.basis` prefixes by SOURCE, not by lens (`claim-level: ` for the curated panel,
     CPIC pharmacogenomics and GWAS statements, and ClinVar in `clinical.py` ~l.940;
     `paper-type proxy: ` for SNPedia genotypes and genosets; `score-level: ` for polygenic
     scores, "the score's published validation"), and `tools.py` ~l.4164-4167 says `fun` "is
     no longer the exception". `tests/test_fun_traits.py` ~l.1135-1145 records the old rule
     as false. The corrected rule is in section 5.3 and is the one every text above must
     carry. Besides the places above, these lens-keyed or incomplete sentences are
     corrected by name (complete as far as read; Verification may add):
     - (a) `prompts.py::surprise_me` (~l.57-59): "Call discover() for genotypes that are
       rare in their ancestry" and "mostly from discover()". The default lens is now
       `highlights` (a mixed deck), so the prompt calls `discover(lens='surprising')` for the
       rare-genotype beat and says "mostly from `discover(lens='surprising')`".
     - (b) `prompts.py::good_news` (~l.98): "its grade is a proxy from the kind of studies
       cited" is lens-keyed; rewritten to the `paper-type proxy:` prefix rule.
     - (c) `prompts.py::where_i_stand` (~l.113): "the grade (B to D, from coverage, caveats
       and whether the reference panel matches their ancestry)" omits the score's published
       validation; reworded to the `score-level:` rule (published validation, coverage,
       caveats, ancestry match).
     - (d) `prompts.py::_HOW_TO_TELL` (~l.20-22): "In the surprising, good_news and risks
       lenses it is a proxy ..." and "Polygenic grades (B to D) reflect coverage, caveats and
       ... not the studies". Correction 1 of section 2 replaces both sentences.
     - (e) `skills/genoscope/recipes.md` ~l.17 (`discover()` lens `surprising` as the
       default) and ~l.68-69 (the "Good news" recipe: "Add 'judging by the kind of studies
       cited' ... the grade is a paper-type proxy"; rewritten to the prefix rule), and
       `SKILL.md` l.28 ("`surprising` (the default ...)": the default is `highlights`),
       l.129-136 and l.208-209 as above.
  2. `GoodBasePrompt` ("Web search" section) tells the model to use web search for "current
     clinical guidelines (such as drug-dosing guidance for a pharmacogene)". That contradicts
     the standing limit "no dosing" that this stream writes into `INSTRUCTIONS`; it is
     reworded (section 2).
- `skills/genoscope/SKILL.md` is stale: its description lists seven tools; it says the
  default lens is `surprising` with limit 5 (the default is `highlights`, limit 8); it has
  no `highlights`, `actionable`, `clinical_variants`, `pharmacogenomics`, `lineage`,
  `list_vocabulary`, no gates, no cap/paging text, no blood-group rule.
- `specs/mcp.spec.md` section 8 has a table of 9 rows: `query_variant`, `query_findings`,
  `search_literature`, `polygenic_scores`, `discover`, `genome_summary`, `list_vocabulary`,
  `clinical_variants`, `pharmacogenomics` (read from the file). **`infer_ancestry` has no
  row** and `lineage` is covered only by the subsection after the table ("Lineage (deep
  ancestry)"); the other 9 tools are present. Section 5 item 1 therefore adds two rows
  (`infer_ancestry`, `lineage`), fixes the stale Status column on the other 9, and leaves
  the lineage subsection in place. Section 10 says `INSTRUCTIONS` is "at most 2,000
  characters" and lists the old prompts.
- **The plan's wording does not match the code.** The plan says `clinical_variants` is
  opt-in via `include_clinical=True`. No such parameter exists (`grep include_clinical
  mcp_server` is empty). The real gates are described next.
- **The two opt-in gates, as implemented:**
  1. *The clinical gate.* ClinVar pathogenic / likely pathogenic findings come only from
     `clinical_variants`; `discover` (including `risks`) and every other tool never read
     `clinvar.db`. The tool is to be called only when the person asks.
  2. *The sensitive-genes gate.* `clinical_variants(include_sensitive=False)` holds back
     genes that need a second opt-in (BRCA1/2 and adult-onset neurodegeneration genes); they
     are counted only when neither `gene` nor `acmg_only` is given; a direct `gene=` query
     for one returns a fixed note and no count. The docstring says to ask the person
     before including them.
- **Response cap:** `config.max_response_chars()` = `$GENOSCOPE_MAX_RESPONSE_CHARS`, default
  50,000 characters of serialized JSON. For `Capped` list responses `tool_guard` drops
  trailing items, sets `truncated=true` and `truncation` ("... continue from offset=N");
  if a single item alone overflows, the tool returns `error_type="response_too_large"`
  with a by-id suggestion; `search_literature(pmid=...)` and `query_findings(rsid=...)`
  are cap-exempt. `pharmacogenomics` and `lineage` have their own bounds (`pgx.py` ~l.712,
  `lineage.py` ~l.1598-1615). The implementer must confirm, per tool, which of these
  applies before the instructions say it (see Verification).

## Spec body

### 1. `INSTRUCTIONS`

Replace the string in `mcp_server/app.py`. Requirements:

1. Length: **2,000 to 3,000 characters** (brief). The test ceiling moves from 2,100 to
   3,000 and a floor of 2,000 is not tested (a floor would only reward padding). The
   measured length of the final string is written into the PR and into
   `specs/mcp.spec.md` section 10. The subject line appended at initialize
   (`_subject_line`) is not counted and is unchanged.
2. It names all 11 tools, every lens (`highlights`, `actionable`, `surprising`,
   `good_news`, `risks`, `polygenic_extremes`, `fun`), the order of work (D3), the
   cost classes, the two gates, the cap and how to page, and the limits.
3. **Limits are stated here in plain sentences (D2, amended by D6)**, and quoted, not paraphrased
   (D4), from the sources that already carry them. A test ties each quotation to its
   source constant (section 6) so a reworded source breaks the build instead of drifting.
4. Everything stated is checked against the code (Verification).

Draft (the implementer may tighten wording, but not drop an item or paraphrase a
quotation). **Measured draft length (Python `len`, this block as written below):
3,011 characters including the 33-character placeholder `[COST SENTENCE, from
measurement]`, i.e. 2,978 without it.** (The first draft measured 2,895 / 2,862; the two
rewrites below, the evidence-basis sentence and the quoted assumed-reference sentence, add
116.) Headroom for the cost sentence is therefore **22 characters** before the 3,000
ceiling, which is not enough to name the slow tools and, if Verification step 3 requires
it, the stored-statistics prerequisite for `genome_summary`. **Cut order** (apply in this
order, stopping as soon as the total is <= 3,000; never cut a sentence pinned by test 4 or
a standing limit from the brief):
1. Fold "Do not open with the slow tools." into the cost sentence (about 32 characters).
2. "Inferred sex never overrides what the person says." (51; `genome_overview` already
   carries it and `GoodBasePrompt` keeps it).
3. "Never open with serious disease risk." (37; `GoodBasePrompt` and `_HOW_TO_TELL` keep it).
4. "Neither gate is yours to open for them." (39).
5. The example in "For keyword search use the clinical name (...)" down to "For keyword
   search use the clinical name." (about 40; the pinned substring `clinical name` stays).
That is about 199 characters of cuts available, so a cost sentence of up to about 220
characters fits. The cost sentence has the form "Cost: <tools measured as seconds> take
seconds, the rest milliseconds; <stored-statistics prerequisite if measured>; open with
genome_summary and discover." Final length is measured after the cost sentence is written
and recorded in the PR and in `specs/mcp.spec.md` section 10.

```
This server serves the genome of one person who consented to its analysis. Information, not medical advice.
Order: genome_summary first, then discover(), then the specific tool; follow each result's `next` calls and read `notes`. discover lenses: highlights (default), actionable, surprising, good_news, risks, polygenic_extremes, fun. Drill down with query_variant, query_findings, infer_ancestry, polygenic_scores, search_literature, lineage, pharmacogenomics; list_vocabulary only if you cannot read genome://prs/topics or genome://mesh.
Cost: [COST SENTENCE, from measurement]. Do not open with the slow tools.
Gates: clinical_variants returns disease-causing ClinVar variants and is called only when the person asks. Even then, include_sensitive=True (BRCA1/2, adult-onset neurodegeneration genes) only after asking them again. Neither gate is yours to open for them. Never open with serious disease risk.
Paging: a response over 50,000 characters is cut with truncated and a note naming the offset to continue from; a single item too large returns response_too_large. Page with limit and offset (max_results for search_literature).
Tell three to five findings, not a list: what they carry; how common it is in their ancestry (quote the rarity phrase; none means unknown); how sure the science is; what it means or how to check it; one caveat. Grades: A well established, B good evidence, C early or mixed evidence, D or none unverified, treat as trivia. Each result's `evidence.basis` starts with what the grade rests on: 'claim-level:' (the claim itself was judged), 'paper-type proxy:' (say 'judging by the kind of studies cited'), 'score-level:' (a polygenic score's published validation, its coverage and ancestry match). For papers use evidence_label. Cite the PMIDs results carry; the literature mirror is a subset of PubMed, so say when it has nothing. For keyword search use the clinical name ('heart attack' -> 'myocardial infarction').
Limits, always:
- No medical advice, no dosing. Never suggest starting, stopping or changing a medicine without a clinician or pharmacist.
- Predicted blood group is a prediction, not a blood test: never use it for transfusion or any medical decision.
- Ancestry is "genetic similarity to a reference set, not a statement of identity". It reports the genome as closest to the 1000 Genomes reference samples, which have "no samples from large parts of the world"; a confident-looking score can still be the nearest wrong group. Haplogroups describe one line of descent.
- no_coverage means the site was not read, not "you don't carry it". An assumed reference genotype is a likely answer, not a measured one.
- A polygenic percentile is a rank against a reference panel, not a diagnosis; read it against base_rate. Do not multiply odds ratios of findings sharing a clump_id.
- Research-grade results, not clinical tests: confirm a serious finding with a clinician. Never read a missing finding as reassurance. Inferred sex never overrides what the person says.
```

Notes on the draft:
- "disease-causing" describes how the tool is used, not a claim of the data; the
  tool's own `statement` says research-grade. The cap sentence must be reduced to the
  generic form ("capped at 50,000 characters; if cut, `truncated` is true and the note
  says where to continue") for any tool whose Verification step shows a different
  mechanism.
- Dropped from the old text because the new text covers it or it is per-tool: the
  five-beat pattern is kept in compressed form; "Pigmentation is a story of human
  migration" and "playful for traits, calm for health" move to the prompts (`_HOW_TO_TELL`
  already carries them); `genome://prs/topics` stays via the `list_vocabulary` clause.
  The existing test pins `genome://prs/topics`, `subset of PubMed`, `clinical name`, `PMIDs`,
  `base_rate`, `clump_id`, `no_coverage`, `assumed reference`, `not a diagnosis`,
  `evidence_label`, `not medical advice`, `three to five`, `treat as trivia`,
  `judging by the kind of studies cited`, `` `next` `` and `discover()`; the draft keeps
  all of them (`not a diagnosis` and `assumed reference` verbatim; `not medical advice`
  appears in the first line).
- **Evidence-basis note.** The draft's grade sentence is keyed to the `evidence.basis`
  prefix, not to the lens, because that is what the merged code does (`tools.py`
  ~l.2836-2842). "Judging by the kind of studies cited" is said only when `basis` starts
  `paper-type proxy:`. The polygenic clause was re-checked against `_prs_basis`
  (`tools.py` ~l.3248): a `score-level:` basis states coverage, the number and ancestries
  of published PGS Catalog evaluations (or "no published evaluation" / "no validation
  metric stored"), an ancestry-mismatch note and caveats. So "the score's published
  validation, its coverage and ancestry match" is true; "reflect coverage and ancestry
  match" alone (the old wording) omitted the validation and is replaced. The
  implementer re-reads `_prs_basis` before finalising.
- **Assumed-reference source (D4).** The quoted sentence is "An assumed reference genotype
  is a likely answer, not a measured one." It is the standing wording of the old
  `INSTRUCTIONS` and of `prompts.py::_GOOD_BASE_PROMPT` ("Honesty rules", first bullet), the
  shared source the test compares against (section 6, test 4). The draft's earlier wording
  ("an absent variant call is an assumption, not a measurement") matched no string in the
  code and is dropped; the whole-genome qualifier lives in the tool notes and caveats
  (for example `lineage.py` ~l.1169, "This is an assumption, not an observed call", which
  is a per-result caveat and is not quoted here).

### 2. Prompts (`mcp_server/prompts.py`)

D5: one prompt per use the surface supports; a prompt that cannot be run end to end on
the real genome does not ship. Every prompt names, as `tool(...)` calls, the tools it
uses, with parameters that exist.

| Use (brief) | Prompt | Status | Tools named |
|---|---|---|---|
| first look at the genome | `genome_overview` | keep, reword step 2 to call `discover()` first (the mixed deck), then `lens='fun'` and `lens='good_news'` | `genome_summary`, `discover` |
| light run through the fun traits | `fun_traits` | keep as is (already the guessing game) | `discover(lens='fun')` |
| careful look at the clinical gate | `clinical_check` | **new** | `clinical_variants`, `query_variant`, `search_literature` |
| pharmacogenes before a pharmacy conversation | `pharmacy_prep` | **new** | `pharmacogenomics` |
| deep ancestry | `deep_ancestry` | **new** | `infer_ancestry`, `lineage` |
| one trait from claim to evidence | `trait_to_evidence` | **new** | `discover(lens='fun')`, `query_variant`, `query_findings`, `search_literature` |
| topic by name (existing `deep_dive(topic)`) | `deep_dive` | keep; step 2 gains one clause: if `genome://prs/topics` cannot be read, find the topic with `list_vocabulary(kind='prs_topics', contains='<word>')` (this is the one prompt that carries `list_vocabulary(`, see section 6 test 6) | `query_findings`, `polygenic_scores`, `search_literature`, `list_vocabulary` |
| surprise / good news / where I stand / ancestry story / variant briefing / persona | unchanged names | keep names; `surprise_me` changes its calls to `discover(lens='surprising')`; `good_news` and `where_i_stand` change their grade sentences (known-stale list (a)-(c) in "Current state"); plus any other false sentence Verification finds | as today; `surprise_me` names `discover(lens='surprising')` |

Content rules for the new prompts:

- `clinical_check` (D8, decided: asks before the first call, even though the person chose
  the prompt, because a host or assistant can invoke a prompt unchosen and a menu click
  can be accidental): begins by asking the person whether they want to look at clinically
  classified variants and what that can mean (carrier status, a finding that needs lab
  confirmation, and that most people carry few or none); proceeds only on yes. Calls
  `clinical_variants()`, defaults (`min_stars` 2, `include_sensitive` false). Offers the
  sensitive-genes step only if the person asks for it, and asks again before
  `include_sensitive=True`. Reads `cannot_see` aloud; never states "nothing found" as
  reassurance. Offers genetic counselling for a serious finding. Uses `query_variant(rsid=...)`
  to show call quality, `query_variant(chrom=..., pos=...)` when a finding has no rsID
  (`clinical_variants` matches by position), and `search_literature(pmid=...)` only for
  cited papers.
- `pharmacy_prep`: calls `pharmacogenomics()`, then `pharmacogenomics(gene=...)` for genes
  the person names. Tells, per gene, the phenotype, what was assumed (`assumed_reference`
  sites) and what is ambiguous (`ambiguity`), and which genes are in `not_callable` with
  the reason (CYP2D6, G6PD, HLA-A, HLA-B). Ends by suggesting the person bring the
  printed result to a pharmacist or clinician; it never suggests a dose or a change.
  CPIC `classification` is a strength of recommendation, not an instruction. (No
  `query_variant` step: the tool's own `assumed_reference` and `ambiguity` fields carry
  the call-quality information.)
- `deep_ancestry`: `infer_ancestry()` for the superpopulation (no `discover` step), then `lineage()` and reads
  each of the four sections' `available` / `reason`. Uses the finer-ancestry `statements`
  as given, and the mandatory regions sentence. Haplogroups: one line of descent. Archaic
  alleles: specific alleles, never added into a percentage.
- `trait_to_evidence`: takes one trait from `discover(lens='fun')`, tells the claim and its
  curated grade, then walks claim -> genotype (`query_variant(rsid=...)`, with `status`
  and call quality) -> SNPedia page and cited PMIDs (`query_findings(rsid=...)`) -> one
  paper (`search_literature(pmid=...)`, described by `evidence_label`). Ends with the
  insight's `self_check` question.
- **Limits are not repeated in the new prompts (D2).** Each new prompt carries one line:
  "Follow the limits in the server instructions." Where the tool's own response carries
  the disclaimer (clinical findings, pharmacogenomics, predicted blood group) the prompt
  tells the model to read it out as returned. `GoodBasePrompt` repeats the standing limits (D6, below).
- Menu descriptions (first docstring line) stay one line, <= 100 characters (existing
  test).
- **Mandatory corrections to `_HOW_TO_TELL` and `GoodBasePrompt`** (these are not
  conditional on Verification):
  1. `_HOW_TO_TELL` beat 3 and the `GoodBasePrompt` "Telling a finding" sentence
     ("outside the fun lens say ... except for polygenic scores", `prompts.py` ~l.201-205)
     are rewritten around the `evidence.basis` prefix, in the same words as the
     `INSTRUCTIONS` sentence: say "judging by the kind of studies cited" only when `basis`
     starts `paper-type proxy:`; a `claim-level:` grade rates the claim itself; a
     `score-level:` grade rests on the score's published validation, coverage and ancestry
     match. The "In the fun lens the grade rates the claim itself" sentence in
     `_HOW_TO_TELL` goes.
  1a. Sentences (a)-(c) of the known-stale list in "Current state" are rewritten in the
     same words as correction 1 (`good_news`: say "judging by the kind of studies cited"
     only when `basis` starts `paper-type proxy:`; `where_i_stand`: a `score-level:` grade
     rests on the score's published validation, coverage, caveats and ancestry match).
  2. The `GoodBasePrompt` "Web search" clause "current clinical guidelines (such as
     drug-dosing guidance for a pharmacogene)" is reworded, because it invites exactly
     what the standing limit "no dosing" forbids. New wording: "recent research, published
     guidelines the person can take to a pharmacist or clinician (never a dose or a change
     to a medicine), or when the local literature has nothing." Section 6 test 9 pins it. Likewise the `pharmacogenomics` docstring sentence "... CPIC's
     `classification` - its strength of recommendation for that phenotype, often to use the
     standard dose." (`pgx.py` ~l.1616) is reworded so it no longer passes test 9 only via
     the substring "not" inside "phenotype": "... its strength of recommendation for that
     phenotype; it is never an instruction to take a dose." No allow-list is used.
     Likewise the `polygenic_scores` docstring sentence "`raw_score` sums weight x dosage
     (OR/HR in log space)." (allele dosage, not drug dosing) matches `dosage` with no limit
     word; it is reworded to "`raw_score` sums weight x effect-allele count (OR/HR in log
     space)." Test 9 keeps its regex (`dos(e|es|ing|age)`); the wording changes, not the
     regex. These two sentences are the only current failures of test 9.
  3. `GoodBasePrompt` is extended to name `pharmacogenomics`, `clinical_variants` (only
     when asked), `lineage` and `list_vocabulary` as bare tool names, in the style of the
     existing "Where to start" sentence. Measured today: `_GOOD_BASE_PROMPT` is **2,838
     characters** against the 3,000 ceiling (162 headroom); corrections 1 and 2 are
     roughly length-neutral. **D6 (decided): the standing limits are repeated in
     `GoodBasePrompt`** (dosing, predicted blood group, finer-ancestry wording, assumed
     reference, "never advise changing a medicine"), about 600 characters, and the
     `GoodBasePrompt` ceiling is raised from 3,000 to about 3,700 (the implementer sets
     it to the measured length rounded up). The `INSTRUCTIONS` copy and the
     `GoodBasePrompt` copy are built from the same source fragments and test 4 asserts
     each pinned fragment occurs in both, so the two cannot drift. Per-tool text still
     points at the limits rather than repeating them; only these two full statements
     exist. Reason: the web chat reaches the model only through `GoodBasePrompt`.

### 3. Tool docstrings

Goal: the schema alone is enough to call each tool correctly. Because the schema carries
no parameter descriptions today, the docstring is the only place. **D7 (decided):
parameter documentation stays in the docstrings in this stream**; moving it into
`Annotated[..., Field(description=...)]` would change the published `inputSchema` (D1), so
the goal is only partly met and the move is a named follow-up.

Required shape for each of the 11 docstrings, in this order:
1. First sentence: "Use when ..." (extends the existing rule from 5 tools to all 11).
   **Exception, decided: `genome_summary` keeps "Use first when ..."** (`tools.py` ~l.2800),
   because "first" is the signal that it is the entry point, and
   `tests/test_summary_hooks.py` ~l.1343 asserts `"Use first"` is in its description. That
   test is not edited. The section 6 test 1 therefore requires the prefix "Use when" for
   ten tools and "Use first when" for `genome_summary`, as an explicit one-entry map.
2. What it returns, in one or two sentences, naming the fields a caller reads.
3. **Cost class** in a few words where it matters: panel and local-table tools are
   milliseconds, the others seconds, per the measured table (Verification step 3). A tool
   with no measurable cost says nothing.
4. **Parameters**: every parameter, backticked, with what it does, its default, its unit
   or range (max), and the failure to expect (invalid value -> which error; missing
   required -> which error; out-of-range -> clamped to what).
5. Pointers, not boilerplate (D2): "limits in the server instructions". The phrase
   "not medical advice" is removed from `discover`'s and `genome_summary`'s docstrings
   (their responses do not carry it) and replaced by that pointer; `tests/test_discover.py`
   ~l.984-997 pins "not medical advice" in the `discover` description, so that one
   assertion is edited (see 3.1). Only the
   disclaimers the tool's response already carries today stay in the docstring:
   `pharmacogenomics` (never suggest starting, stopping or changing a medicine without a
   clinician or pharmacist), `clinical_variants` (research-grade; confirm in a clinical
   lab), predicted blood group is stated by the trait's own sentences, not the docstring.

Facts each docstring must get right (all read from the code at the time of writing; the
implementer re-reads them). **This table is not exhaustive: the function signature is the
authority, and test 1 checks every parameter in `inputSchema`.** Entries below add the
parameters the first draft omitted:

| Tool | Parameters and defaults to state | Failure to state |
|---|---|---|
| `query_variant` | `rsid` or both `chrom` and `pos`; `build` GRCh37 default or GRCh38 (lifted to GRCh37; rsIDs never lifted) | neither given -> error "provide either rsid, or both chrom and pos"; miss -> `not_found`, not proof of absence |
| `query_findings` | `rsid` (by-id fetch of one page, cap-exempt), `gene`, `chrom`, `min_magnitude`, `max_magnitude`, `keyword` (a string or list; formal biomedical terms), `limit` 25 (clamped 1-100), `offset` 0, `order_by` magnitude_desc/magnitude_asc/gene/chrom_pos, `repute` Good/Bad, `clump` false, `include_retracted` false, `population` | invalid `order_by` -> error listing choices; zero keyword matches -> `suggestion` |
| `infer_ancestry` | none | `superpopulation` null when too few markers |
| `search_literature` | `query` (string or list; needs cached full text), `max_results` 10 (clamped 1-50), `offset`, `include_abstract` true, `order_by` relevance/year/evidence, `include_retracted` false, `pmid` | neither `query` nor `pmid` -> error; invalid `pmid` -> error with example; `order_by` invalid -> error listing choices |
| `polygenic_scores` | `score_id`, `trait`, `population` (superpopulation code; confirm accepted values), `min_coverage` 0.9, `limit` 25 (1-100), `offset`, `order_by` `percentile_then_coverage` (default) / `coverage_desc` / `trait`, `best_per_trait` false, `topics` validated against `genome://prs/topics` | unknown topic -> rejected with the valid list; invalid `order_by` -> error |
| `genome_summary` | none | no genome -> standard `ErrorOut` |
| `discover` | `lens` default `highlights`, `min_evidence` 'B', `population` inferred when omitted, `limit` default 8 for highlights else 5, max 25, `offset` 0 | invalid lens / grade / population -> error listing choices; empty lens -> reason in `notes` |
| `clinical_variants` | `min_stars` 2 (integer 1-4; **out of range, including 0, is a structured error "invalid min_stars ...; choose an integer 1-4 (0-star records are never reported)", not a clamp**, `clinical.py::_validate`), `gene`, `acmg_only` false, `include_sensitive` false, `limit` 10 (1-25) and `offset` >= 0 (**both validated, not clamped, unlike `query_findings`, `polygenic_scores`, `search_literature` and `discover`: an out-of-range `limit` is a structured error "invalid limit ...; choose 1-25" and a negative `offset` is rejected**, `clinical.py::_validate`; the docstring must not copy the clamp wording) | missing catalog -> structured `not_found` with the build command |
| `pharmacogenomics` | `gene` optional | genes outside the panel appear under `not_callable` with the reason; an unknown `gene` string raises a `GenoscopeError` "unknown gene ...; supported: ..." (`pgx.py` ~l.1558); a supported gene that cannot be called on this genome returns `genes=[]` with the gene listed under `not_callable` (`pgx.py` ~l.1580); state both |
| `lineage` | `population` AFR/AMR/EAS/EUR/SAS, case-insensitive, default inferred | invalid code -> `GenoscopeError`; a failed section -> `available: false` plus a `notes` line, never a tool failure |
| `list_vocabulary` | `kind` 'prs_topics' or 'mesh' (required), `contains`, `limit` 50 (max 200), `offset` | invalid `kind` -> error listing choices |

Where the code does not do what the docstring would naturally promise (for example a
parameter that is clamped silently), the docstring states what happens; if that behaviour is the
problem, it goes to "Follow-ups".

Budget (D2 keeps boilerplate out so this fits):
- Per tool: <= 1,500 characters whitespace-normalised, `query_findings` <= 1,900 (the
  existing test, unchanged).
- Total of the 11 normalised descriptions must not exceed the pre-stream total of
  **14,200**; the implementer measures the final total and a test pins it (ceiling = the
  measured final figure rounded up to the next 100). The measurement of the whole
  `list_tools` JSON (descriptions plus `inputSchema`) before and after is written into the
  PR.
- **Resolution if the two hard requirements collide** (rule 4, every parameter with default,
  range and failure; versus the 14,200 total and the per-tool ceilings). `discover` (1,450
  today, pinned < 1,500 in `test_discover.py` and `test_fun_traits.py`, with about ten
  pinned substrings kept) and `query_findings` (1,885 of 1,900, 13 parameters) have almost
  no room. Order of giving way: (1) prose about internals; (2) for `discover`, the
  `sensitivity` / GWAS-mirror sentence and any example beyond the three pinned ones; for
  `query_findings`, SNPedia wiki detail and explanations of `repute` / `population` beyond
  default and values; (3) cost-class words. A parameter's name, default, range and failure
  text is never dropped, and no per-tool or total ceiling is raised silently. If the total
  still exceeds 14,200 after (1)-(3), the implementer reports the measured figure in the PR
  as a follow-up, and the total-test ceiling is the measured figure rounded up as above.
- Text goes first to what a caller needs to avoid an error, last to prose about internals
  (for example how `raw_score` is computed, SNPedia wiki details), which may be cut or
  moved to `specs/mcp.spec.md`.

#### 3.1 Docstring pins in other test files (enumerated; each is kept or edited)

The rewrite of the 11 docstrings must not break these. For each, the substring is kept
unless the table says the test is edited. Test edits are limited to what is listed.

| Test (file, approx. lines) | What it pins | Decision |
|---|---|---|
| `tests/test_discover.py` 984-997 | `discover` description contains the exact sentence "Use when the user asks what is interesting, surprising, good or notable about their genome and you don't know what to look up."; the three example calls `discover()`, `discover(lens='good_news')`, `discover(lens='polygenic_extremes', min_evidence='C')`; `PROXY`, `base_rate`, `low_confidence_call`, `clump_size`, `do not re-rank`; length < 1,500 | **Kept**: the opening sentence, the three examples and those five tokens stay verbatim. `PROXY` stays and is true (`tools.py` ~l.5527 uses it with the `paper-type proxy:` prefix). |
| same, `"not medical advice"` | the phrase in the `discover` description | **Test edited**: the phrase is dropped from the tuple. It conflicts with rule 5 above (pointers, not boilerplate; `discover`'s response does not carry the disclaimer, only the docstring did) and with D2; the disclaimer lives in `INSTRUCTIONS` line 1 (pinned by `test_instructions_say_where_to_start_and_how_to_tell`). Replaced by an assertion that the description contains "server instructions". |
| `tests/test_fun_traits.py` 1133-1145 | `discover` description contains "fun (curated checkable traits" and the three prefixes `claim-level:`, `paper-type proxy:`, `score-level:`; < 1,500 | **Kept**: the `fun (curated checkable traits` clause and the three prefixes stay in the `discover` docstring. They are also the facts the new grade rule rests on. |
| `tests/test_pharmacogenomics.py` 988-995 and 1789-1796 | description starts "Use when", <= 1,500, contains "CYP2D6" and "not a clinical test"; docstring (`pharmacogenomics.__doc__`, normalised) contains `pgx.NEVER_ADVISE`, "not a clinical test", "X-linked", and does not contain "HLA typing would be needed" | **Kept**: all of them stay. This is one of the two tools whose docstring keeps its disclaimer (rule 5). |
| `tests/test_clinical_variants.py` 829-832 and 1364-1372 | `_LIT_DOCSTRING` (the "confirm in a clinical lab" sentence) is a substring of the normalised `clinical_variants` description; starts "Use when"; <= 1,500; `inputSchema` properties are exactly `min_stars, gene, acmg_only, include_sensitive, limit, offset` | **Kept**: `_LIT_DOCSTRING` verbatim; the parameter set is unchanged (D1). |
| `tests/test_lineage.py` 2678-2689 | `lineage` description starts "Use when", <= 1,500, every `name(...)` in it is a registered tool, and it contains "percentage", "one line of descent", "sub-branches", "available" | **Kept**: all four words stay (they are also the facts `deep_ancestry` relies on). |
| `tests/test_api_upgrades.py` ~559 | `list_vocabulary` description starts "Use when" | **Kept.** |
| `tests/test_summary_hooks.py` ~1343 | `genome_summary` description contains "Use first" | **Kept**: see rule 1 above. |
| `tests/test_clinical_variants.py` ~2395-2399 | `clinical_variants.__doc__` contains the exact sentence "Each finding's `grade`/`basis` rest on ClinVar's review status, not on discover's grades." and its length is < 1,500 | **Kept**: the sentence stays verbatim; the rewrite stays under 1,500. |
| `tests/test_pharmacogenomics.py` ~1767 | the `pharmacogenomics` docstring does not contain the word "affected" | **Kept**: the rewrite does not use "affected". |
| `tests/test_allele_frequencies.py` ~764-765 | the `query_variant` and `genome_summary` docstrings do not contain "novel" (the `query_variant` and `genome_summary` docstrings) | **Kept**: the rewrite does not use "novel" in either. |

The implementer greps `tests/` for `.description`, `__doc__` and `list_tools` after the
rewrite and adds any further pin found to this table in the PR rather than editing it
silently.

### 4. `skills/genoscope/SKILL.md` (and `recipes.md`)

Bring the skill to the finished surface. Required changes:
- Front-matter `description`: list all 11 tools; keep the trigger sentence.
- Section 1: `discover` default `highlights` (a mixed deck over all five sources, holding
  nothing back; read each insight's `sensitivity` — D49 removed the `serious` hold-back
  this line originally described), limit 8 for highlights else 5,
  max 25; add `actionable`; keep the other lenses.
- New short sections, each pointing to the limits instead of restating them at length:
  *Cost order* (cheap tools first), *The two gates* (clinical, sensitive genes; ask first),
  *Paging and the 50,000-character cap* (`truncated`, `truncation` offset,
  `response_too_large`, by-id fetch), *Pharmacogenomics*, *Deep ancestry* (haplogroups,
  archaic alleles, finer ancestry wording), *`list_vocabulary`*.
- Evidence section gets the grade table of section 5.3, organised by `evidence.basis`
  prefix (claim-level, paper-type proxy, score-level; ClinVar stars via
  `clinical_variants`' own `grade`/`basis`).
- **Known-stale SKILL.md text, corrected by name (line numbers as read; the file has no
  "Telling a finding" passage, that is `prompts.py`):** the default-lens line (~l.28,
  "`surprising` (the default; genotypes rare in the person's ancestry)": the default is
  `highlights`); the evidence-section bullets (~l.129-136: "`fun` lens: a curated,
  claim-level grade", "`surprising`, `good_news`, `risks`: a proxy ... grade A is common
  under this proxy", "`polygenic_extremes`: graded B to D ... from the score's coverage");
  and "Mistakes to avoid" (~l.208-209, "Outside the `fun` lens, grade A means the page cites
  strong study types"). Each is rewritten around the `evidence.basis` prefix: the proxy
  caveat applies only when `basis` starts `paper-type proxy:`.
- The skill is a different surface from `INSTRUCTIONS` and is read only when invoked, so
  it may repeat the limits in full there. This is the one deliberate duplication allowed
  under D2, and it is guarded: any pinned limit fragment from section 6 test 4 that
  appears in `SKILL.md` must be identical to the source fragment (section 6 test 10).
  A limit the skill paraphrases instead of quoting is not allowed to reuse the pinned
  wording partly; it either quotes the fragment exactly or points to the server
  instructions. **(Tightened after D49: the "or points to the server instructions"
  branch is gone. With both filters removed the standing limits are the whole of what
  stands between published source text and a reader, and `SKILL.md` is the surface a
  client may load INSTEAD of the instructions, so its limits section must QUOTE every
  fragment. The branch made deleting a limit from the skill a green change.)**
- `recipes.md`: replace "`discover()` (lens `surprising`)" (~l.17; where the recipe wants
  rare genotypes keep `discover(lens='surprising')` explicitly, otherwise name the default
  `highlights`), rewrite the "Good news" recipe (~l.68-69, "Add 'judging by the kind of
  studies cited' ... the grade is a paper-type proxy") to the `basis`-prefix rule, and fix
  any other stale default;
  add recipes matching the four new prompts. Every `tool(...)` call in either file is
  checked by the same test as the prompts (section 6).
- Worked example in section 3 stays an invented illustration, labelled as such.

### 5. `specs/mcp.spec.md`

One coherent description of the finished surface; replace stale statements rather than
appending. Add near the top of section 8 an "at a glance" block with four tables, and make
the per-tool text below it consistent with them:

1. **Tool table:** all 11 tools; columns: tool, module, sources, cost class (from the
   measurements), one-line use, gated yes/no. Fix the old 9-row table (and its
   Status column) rather than adding a second one.
2. **Lens table:** the 7 lenses; columns: lens, what it returns, default limit, how its
   grade is computed, held-back items. `highlights` is the default.
3. **Grade table:** A-D wording, then the grade kinds keyed by `evidence.basis` prefix
   (what `tools.py` ~l.2836-2842 defines), not by lens:
   | `basis` prefix | Source | Where it appears | What the grade rests on |
   |---|---|---|---|
   | `claim-level:` | curated panel (`fun` lens), CPIC pharmacogenomics statements, GWAS Catalog statements; ClinVar in `clinical_variants` (`clinical.py` ~l.940, review stars) | `fun`, and wherever those statements surface; `clinical_variants` | the claim itself was judged (curated replication/mechanism; CPIC level; replicated GWAS pair; ClinVar review status) |
   | `paper-type proxy:` | SNPedia genotypes and genosets, including the degraded path | `surprising`, `good_news`, `risks`, `highlights`, `actionable` for such insights | the type of papers the SNPedia page cites; does NOT judge whether the claim is right; say "judging by the kind of studies cited" |
   | `score-level:` | PGS Catalog polygenic scores | `polygenic_extremes`, `polygenic_scores` (B-D) | the score's published validation (`_prs_basis`: evaluation count, ancestries), coverage, caveats and reference-panel ancestry match |
   Literature is separate: `evidence_tier` 1-4 and `evidence_label` describe a paper's type, not a grade. ClinVar stars are reported by `clinical_variants` as its own `grade`/`basis`. The implementer re-checks the "A and B only" statement for the curated panel against `traits_panel.json` before keeping it, and checks which lenses can carry a mix (a lens may contain insights with different prefixes; the rule is per insight).
4. **Gates and limits table:** the two gates (what opens them, who decides, what they
   return when closed), the 50,000-character cap and its three outcomes (`truncated`,
   `response_too_large`, cap-exempt by-id fetches), and the standing limits with the
   source constant each quotation comes from (the same mapping the test uses; the
   blood-group source is the four non-`indeterminate` `abo_blood_group` outcomes).

Also: section 10 rewritten for the new `INSTRUCTIONS` (measured length, content list,
"advisory, not enforceable" paragraph kept), the prompt list (13 prompts), and the
"`tests/test_steering_text.py` pins ..." sentence updated; section 19 status line for this
stream. Lineage subsection stays, with its caps text, but is cross-referenced from the
table. Do not edit unrelated sections (Rule 3).

### 6. Tests (`tests/test_steering_text.py`, extended; hermetic, no database)

Each test states in its docstring the failure it prevents (existing convention).

1. **Tool set and docstrings** (fails when a tool is added or renamed without its
   docstring): an explicit `EXPECTED_TOOLS` set of 11 names must equal the registered
   set, so adding or renaming a tool fails until the set, and therefore the test author's
   attention, is updated. For every tool, on the whitespace-normalised description:
   - it starts with its prefix from an explicit map: "Use when" for ten tools, "Use first
     when" for `genome_summary` (section 3, rule 1);
   - every parameter in `inputSchema.properties` appears backticked (`` `rsid` ``);
   - **default rule (exact).** For every parameter whose schema `default` is present and not
     null, the description must contain the default, matched case-insensitively, as
     follows: a string default (for example `GRCh37`, `highlights`, `magnitude_desc`,
     `percentile_then_coverage`, `relevance`) as that exact string, so long enum defaults
     are matched in full, **and it must appear quoted or backticked as a token** (`'B'`,
     `"B"` or `` `B` ``; for a longer word default a quoted/backticked occurrence or a
     word-boundary match is accepted), so that a single-letter default such as
     `discover.min_evidence` = 'B' cannot pass on the letter "b" occurring inside any word; a boolean default as the lowercase word `true` or `false` (so
     `False` is satisfied by "false" and vice versa), on word boundaries; a nonzero
     number as its decimal text on word boundaries (`\b25\b`, `\b0\.9\b`; a regex
     lookaround forbids matching inside a longer number); **a zero default
     (every `offset`) and any default of `0`/`0.0` is exempt**, because the character `0`
     matches almost any text, and instead the parameter's backticked mention is
     enough. A parameter whose default is `None`/absent is exempt. The test lists the
     exempt parameters in its failure message so the exemption is visible;
   - the description is within the per-tool budget.
2. **Total budget:** sum of normalised descriptions <= the pinned ceiling (section 3).
3. **`INSTRUCTIONS` length:** <= 3,000 (replaces 2,100). **`GoodBasePrompt` length:** <= the measured length after D6 rounded up (about 3,700; replaces 3,000).
4. **Limits pinned.** Each limit is a normalised (whitespace collapsed), case-insensitive
   whole-token check (`_has`, below) in **both** full statements — `app.INSTRUCTIONS` and
   `prompts._GOOD_BASE_PROMPT` — per the "Both copies (D6)" paragraph after the table,
   which governs; and each quotation is also checked to occur in its
   named source, so a reworded source breaks the test. Fragment / source pairs:
   | Fragment | Source |
   |---|---|
   | "genetic similarity to a reference set, not a statement of identity" | `finer_ancestry.A_PREFIX` |
   | "no samples from large parts of the world" | `finer_ancestry.B_REGIONS` |
   | "never suggest starting, stopping or changing a medicine without a clinician or pharmacist" | `pgx.NEVER_ADVISE` (the constant must contain it) |
   | "never use it for transfusion or any medical decision" | every outcome sentence of entry `abo_blood_group` in `mcp_server/traits_panel.json` whose outcome is not `indeterminate` (the four outcomes that predict a group). The two `indeterminate: true` outcomes ("Blood group not predictable", "Blood group B or A, not predictable") and the entry's caveat (~l.1145, "never use it for transfusion, transplant, pregnancy care or any other medical decision") use different wording and are not the source. |
   | "an assumed reference genotype is a likely answer, not a measured one" (**the assumed-reference rule**, D4) | `prompts._GOOD_BASE_PROMPT` ("Honesty rules", first bullet), the standing wording of the old `INSTRUCTIONS` too; the test asserts the fragment occurs in both `app.INSTRUCTIONS` and `prompts._GOOD_BASE_PROMPT` (normalised, so the source's backslash line continuation is irrelevant) |
   | "closest to the 1000 Genomes reference samples" | `finer_ancestry.CLAUSE_PLACED` (starts "this genome is closest to the 1000 Genomes reference samples from ...") |
   **Both copies (D6).** All six fragment rows above, plus "no dosing", are asserted (normalised,
   case-insensitive substring) in both `app.INSTRUCTIONS` and `prompts._GOOD_BASE_PROMPT`, in
   addition to being checked against their named source, so the two copies cannot drift.
   Asserted in `INSTRUCTIONS` only (not in `GoodBasePrompt`): "no_coverage", "not read", "no medical advice",
   `include_sensitive`, `clinical_variants`, `50,000`, `truncated`,
   `response_too_large`, and the three `evidence.basis` prefixes `claim-level:`,
   `paper-type proxy:`, `score-level:` (matched without regard to the trailing colon boundary, see `_has`; each must occur, and "judging by the kind of
   studies cited" must occur within the same sentence (shared `_sentences` splitter below) as `paper-type proxy:`, so the
   proxy wording cannot be attached to the wrong kind). The number 50,000 equals
   `config.max_response_chars()` with the env var unset (monkeypatch the env).
5. **Lens list complete:** every entry of `tools._DISCOVER_LENSES` appears in
   `INSTRUCTIONS`.
6. **Prompts name real tools.** "Names a tool" means exactly one thing: a match of the
   existing `_CALL` regex (`tool(args)`) whose name is a registered tool, so that
   the parameter check applies to every mention. Bare words do not count. Then: (a) the
   new prompts exist with one-line menu descriptions (<= 100 chars); (b) each new prompt
   `_CALL`-names at least the tools in its section 2 row; (c) the union over all prompts
   of `_CALL`-named tools is all 11. Expected carriers under this definition:
   `genome_summary()` in `genome_overview`; `list_vocabulary(...)` in `deep_dive`
   (section 2); `clinical_variants(` in `clinical_check`; `pharmacogenomics(` in
   `pharmacy_prep`; `lineage(` and `infer_ancestry(` in `deep_ancestry`. `GoodBasePrompt`
   continues to name tools as bare words and is not a carrier. (d) `SKILL.md` and
   `recipes.md` pass the same call check (read from disk; skip fenced worked-example JSON
   blocks); (e) **the first-ask check for `clinical_check`:** in the rendered text, let
   `i` be the index of the first `clinical_variants(`; the text contains a pinned asking
   sentence (the implementer fixes its exact wording, for example "Do you want me to look
   at clinically classified variants?") at an index `< i`, and the first
   `clinical_variants(` call has no `include_sensitive` argument (checked on the
   `_CALL` match of that call); and (f) **the second-ask check:** every occurrence of
   `include_sensitive=True` in the text has, at a lower index, a second pinned asking
   sentence (for example "Do you want me to include those genes too?") that itself
   occurs after the first `clinical_variants(` call. At least one such occurrence is
   required (section 2 mentions it).
7. **Examples run:** not a unit test (hermetic). Verification step 2 does it once on a
   real copy; see below.
   **Shared helpers (tests 4, 9, 10).** `_sentences(text)` splits whitespace-normalised
   text in this order: (1) split the raw text on line-start bullets with `re.split(r"(?m)^\s*- ", text)`, so a bullet is its own piece (an inline ` - ` dash, as in the `pharmacogenomics` docstring, is not a bullet and does not split); (2) whitespace-normalise each piece; (3) split each piece with `re.split(r"(?<=[.!?;])\s+(?=[A-Z`'\"(])", piece)`. A prefix such as
   `paper-type proxy:` does not end a sentence. `_has(word, sentence)` is a
   case-insensitive match using lookarounds, `(?<!\w)` + `re.escape(word)` + `(?!\w)`, not `\b...\b`, so the colon-terminated `evidence.basis` prefixes (`claim-level:`, `paper-type proxy:`, `score-level:`) match when followed by a space or quote. Tests 4, 9 and 10 use these two
   helpers for every pattern match, never bare substrings.
8. Existing tests are kept; the ones whose numbers change (2,100) are edited in place, and
   the one `test_discover.py` assertion named in section 3.1 is edited.
9. **No model-facing text invites dosing:** over `_all_texts()` (it already includes
   `GoodBasePrompt` via the prompt list, so it is not added again), `SKILL.md` and
   `recipes.md`, split with `_sentences`: no sentence matches `\bdos(e|es|ing|age)\b`
   (case-insensitive) unless the same sentence also contains, by word-boundary match, one of
   `never`, `no dosing`, `not`, `without` (the limit sentences themselves). "not" inside
   another word (for example "phenotype") does not count. The `pharmacogenomics` docstring
   sentence that passed only by that accident is reworded (section 2, correction 2), so there
   is no allow-list. The text "current clinical guidelines" and "drug-dosing guidance" do
   not occur. This is what fails on the old "Web search" clause.
10. **Skill limits do not drift:** for each fragment in test 4, plus "no dosing",
    `SKILL.md`'s limits section (normalised, case-insensitive; the implementer pins which
    header) must contain that exact fragment. **Tightened after D49**: the original rule
    accepted the pointer phrase "server instructions" instead, which made deleting a
    limit from the skill a green change, because the section carries that phrase anyway.
    The three `evidence.basis` prefixes stay a whole-file check: they are vocabulary, not
    limits, and `score-level:` is written in the grade table. It may not carry a
    reworded copy: the test also fails if `SKILL.md` contains "judging by the kind of
    studies" in a `_sentences` sentence that does not mention `paper-type proxy`, which is the
    one paraphrase this stream already knows is false. The same paraphrase check runs over
    `recipes.md` and every prompt text (`_all_texts()`), not `SKILL.md` alone. Together with test 4 (fragment equals
    source) this closes the chain source -> `INSTRUCTIONS` -> `SKILL.md`.

## Verification (done by the implementer, results pasted into the PR)

1. **Measure the budget:** before and after, the per-tool and total docstring lengths and
   the size of the JSON `list_tools` response; `len(INSTRUCTIONS)` (must be 2,000-3,000);
   put the figures in `specs/mcp.spec.md` section 10.
2. **Run every example.** Extract every `tool(...)` call from `INSTRUCTIONS`, the
   docstrings, the prompts (rendered, with sample arguments), `SKILL.md` and `recipes.md`.
   Run each against a read-only temporary copy of a real genome (per the plan: a copy
   from `genoscope-rz`, never the live file; no deploy) and record result type:
   success, a documented error, or unexpected. Any unexpected result is fixed in the text
   or listed as a follow-up. Walk each new prompt end to end by hand-executing its call
   sequence on the same copy; D5: one that cannot be run does not ship.
3. **Measure cost classes** for each tool on that copy (cold and warm, three runs each,
   median): this is the basis for the cost sentence in `INSTRUCTIONS`, the cost words in
   the docstrings and the tool table. D3 says milliseconds for the panel tools and seconds
   for literature and "the live summary"; the code shows `genome_summary` reading stored
   statistics (keyed read, milliseconds) and computing live only when they are absent, so
   state the measured case for each, and name the stored-statistics prerequisite if the
   tool is slow without it. No cost word enters the text unmeasured.
4. **Check the cap sentence** per tool: which tools return `truncated`, which can return
   `response_too_large`, which are cap-exempt, and that `pharmacogenomics` and `lineage`
   behave as the generic sentence says; narrow the sentence if not.
5. **Check each quoted limit** against its source constant (test 4 automates this).
6. Run the full suite with no skips.

## Follow-ups (named, not done here; D1)

- The plan's `include_clinical` parameter does not exist; the real gates are the tool
  itself and `include_sensitive`. Decide whether a single explicit opt-in parameter on
  other tools is wanted (a behaviour change).
- Paging parameter names differ (`limit` vs `max_results`); the docs say so rather than
  unify them.
- Any docstring-versus-behaviour mismatch found in Verification step 2 (for example a
  silently clamped value) is listed here with its tool and call, not fixed.
- Per-parameter schema descriptions (D7): add `Annotated[T, Field(description=...)]` to
  every tool parameter once the text has settled, so the schema alone suffices to call
  each tool; a mechanical change to signatures and the pinned `inputSchema` tests, in a
  stream allowed to change the schema.

## Open questions

None open. Former open questions 1-3 are settled by D6 (limits repeated in `GoodBasePrompt`, ceiling about 3,700, both copies pinned to the same fragments), D7 (parameter docs stay in docstrings; schema descriptions are a follow-up) and D8 (the clinical prompt asks before the first call).

Decided without asking (objective): `genome_summary` keeps "Use first when" (test pinned, section 3 rule 1); the `discover` "not medical advice" pin is edited out in favour of D2 (section 3.1); the grade rule is keyed to `evidence.basis` because that is what the merged code does; the `INSTRUCTIONS` test ceiling is raised to 3,000 to
match the brief; the gates are described as implemented (clinical tool plus
`include_sensitive`), not as in the plan; no new prompt takes an argument, because a
trait or gene argument would add a validated input the prompt layer does not have today.

## Deviations

There is no `plan.md` for this stream (brief, spec and decisions only), so the
implementation deviations are recorded here.

1. **Total description budget exceeded: 15,210 against the pre-stream 14,200.** Section
   3's give-way order was applied in full and the per-tool ceilings are all met (the
   largest slack left anywhere is 5 characters), but rule 4 forbids dropping any
   parameter's name, default, range or failure text, and documenting those for 11 tools
   costs more than the slack. Per section 3's own budget clause the total-test ceiling is
   the measured figure rounded up: `DESCRIPTIONS_TOTAL_MAX = 15300`. This is a real
   regression in context cost (+7%) and a named follow-up, not a fixed problem. The
   cheapest future saving is D7: once parameters carry schema descriptions, the
   per-parameter prose can leave the docstrings entirely.
2. **`clinical_variants` lost its `clinical_variants(gene='HFE')` example.** It was the
   only give-way item left that bought enough characters, and it is the one tool with no
   measured cost, so no cost word could be traded away instead. The `gene` parameter is
   still named with its behaviour; only the worked call is gone.
3. **`discover` lost the `sensitivity`/GWAS-mirror sentence** (that an insight can move
   from `health` to `serious` once `data/gwas.db` is built). It survives in `SKILL.md`
   section 12, which is where a reader who needs that nuance is.
4. **`clinical_variants` carries no cost word at all**, by the brief's rule: no figure
   was measured for it, and no cost word may enter unmeasured text. `specs/mcp.spec.md`'s
   tool table says "not measured" rather than guessing from its neighbours.
5. **`polygenic_scores`: "weight x dosage" became "weight x effect-allele count".** The
   no-dosing test (section 6, test 9) is deliberately blunt and allow-list-free, and a
   model skimming a genomics docstring that contains "dosage" is a real hazard, so the
   sentence gave way rather than the rule. Note the small imprecision this introduces:
   `_sum_dosage` (`tools.py` ~l.1696-1752) uses 0/1/2 for called and assumed-reference
   sites but `2.0 * effect_allele_freq`, a fraction, for mean-imputed ones, so
   "effect-allele count" is exact only for the first case. The clause immediately after
   it names mean imputation, which is why the wording was kept.
6. **Verification step 2 could not be run.** It asks for every documented example to be
   executed against the real deployment; no genome, catalog or reference data exists on
   this machine and the tests are hermetic. Every factual claim was instead read out of
   the merged implementation, and the examples are left for the user to run against
   `genoscope-rz` (listed in the hand-off report).
7. **Items 1, 5 and 6 of the review list were already resolved in this spec revision**
   (`_has` already specified with lookarounds, `_sentences` already order-determined,
   the header already reading D1-D8), and the "1,509" baseline the list mentions
   corresponds to nothing: re-measuring gives `lineage` 1,491 normalised (1,589 raw),
   and every figure in section 3's baseline table is correct as written. Only item 4 was
   a genuine contradiction in the spec text, and the test-4 preamble is amended above so
   the "Both copies (D6)" paragraph governs.
8. **`skills/genoscope/SKILL.md` quotes all six limit fragments verbatim** under a pinned
   `## 9. Limits, always` heading, rather than relying on the pointer-to-instructions
   fallback test 10 allows. The skill may be the only text a client loads, and D2's
   one-place rule is about the two full statements, not about a surface that replaces
   them.
