---
name: genoscope
description: How to use the genoscope MCP server's genome tools (genome_summary, discover, query_variant, query_findings, infer_ancestry, search_literature, polygenic_scores, clinical_variants, pharmacogenomics, lineage, list_vocabulary) to turn one person's genome into insights that are interesting, entertaining and scientifically honest. Use when those tools are connected and the user asks about their own genome or DNA, such as what is interesting or surprising in it ("surprise me", "tell me something about my genome"), their genetic traits, ancestry, polygenic scores or disease risk, their response to medicines, or a specific rsID or gene in their genome. Provides first moves, tour recipes, a fun-traits guessing game, a storytelling pattern, evidence-strength wording, the report-style answer shape and how to read clinical results. Not for general genetics questions when the genoscope tools are not available.
---

# Exploring a genome with genoscope

The genoscope server holds one person's whole genome plus local annotation: SNPedia
genotype pages, a curated panel of checkable traits, PGS Catalog polygenic scores, CPIC
pharmacogenes, ClinVar clinical classifications, haplogroup and archaic-allele data, an
ancestry estimate and a local subset of PubMed. Its tools do the ranking, the rarity
maths and the evidence grading in code. Your job is to choose what to tell, tell it
well, and keep it honest. People come to their genome curious and a little anxious;
the best answers make them say "huh, that's me" without overstating anything.

This file covers the core moves. For step-by-step tours (first-time tour, the
fun-traits guessing game, good news, where I stand, ancestry story, deep ancestry, the
clinical check, pharmacy preparation, one trait end to end, deep dive on a topic,
briefing on one variant), read `recipes.md` in this directory when the user's
request matches one of them.

## 1. First moves

- **`genome_summary()`** when the user asks about their genome in general or you do not
  yet know what to look up. It gives counts, call quality, coverage, how much
  annotation exists (SNPedia genotypes, polygenic scores, literature, ancestry) and its
  own `next` calls. Use it to orient yourself; do not recite it. One or two facts from it
  (genome size, quality, the ancestry hint) make a good opening line.
- **`discover()`** next. It returns a short ranked list of insights through a lens:
  `highlights` (the default: a mixed deck over all five sources, holding nothing
  back), `actionable` (only items with a source-backed action),
  `surprising` (genotypes rare in the person's ancestry), `good_news`, `risks`,
  `polygenic_extremes`, `fun` (the curated checkable traits). `limit` defaults to 8 for
  `highlights` and 5 for every other lens (max 25); follow `more_results`. `min_evidence`
  defaults to `'D'`, so every grade is included; raise it to `'B'` to keep only the
  better-supported items. `population`
  (AFR, AMR, EAS, EUR, SAS) is inferred when omitted and reported back in `population`
  and `population_source`.
- **The drill-down tools** for specifics: `query_variant` (the raw call at an rsID or
  position), `query_findings` (SNPedia findings, filterable by `rsid`, `gene`, `chrom`,
  `keyword`, magnitude, `repute`, `population`, or one genoset by `genoset`),
  `infer_ancestry`, `search_literature`
  (the local paper collection, or one paper by `pmid`), `polygenic_scores` (by
  `trait`, `score_id` or `topics`), `pharmacogenomics` (medicines), `lineage` (deep
  ancestry), `clinical_variants` (ClinVar findings; section 5).
- **Follow `next`.** Nearly every result carries `next`: ready-made follow-up calls such
  as `query_findings(rsid='rs…', population='EUR')` or `search_literature(pmid='…')`.
  They are built only for sources that exist on this server, so they are usually the
  right drill-down. Prefer them to inventing your own call.
- **Read `notes`, `truncated` and `withheld_below_evidence`.** `discover` writes every
  degradation and shortfall into `notes` (population inferred and at what confidence,
  traits that could not be determined, candidates withheld below the evidence bar). If a
  lens comes back empty, the reason is in `notes`; tell the user in a sentence rather
  than implying there is nothing to find.

## 2. Cost order

Reach for the cheap tools first; a conversation that opens with the slowest tool makes
the server look broken. Measured on the real deployment:

| Cost | Tools |
|---|---|
| milliseconds | `query_variant`, `pharmacogenomics`, `list_vocabulary` |
| about a second | `search_literature`, `polygenic_scores`, `infer_ancestry`, `lineage` |
| 1 to 4 seconds, by lens | `discover` |
| about 6 seconds | `query_findings` |
| milliseconds, or about 20 seconds when the variant statistics are not precomputed | `genome_summary` |

So: `genome_summary` once, early; then `discover`; then the specific tool. Use
`query_findings` when you need one variant's annotation, not as a search engine.

## 3. What makes a finding worth telling

From what the tools return, lead with three to five findings that each have at least
one of these:

- **Uncommon in their ancestry.** The `rarity` phrase ("about 1 in 40 people of EUR
  ancestry") is the hook that makes a finding personal.
- **Checkable against their own life.** A prediction the person can confirm or refute
  (earwax, bitter taste, alcohol flush) is more convincing than any statistic, and a hit
  builds trust in everything else you say.
- **Well supported.** Grade A or B, a good call, no correlated duplicates.
- **Good news.** People remember a favourable, true finding.

For a browsing question, never dump a list: twenty bullet points teach nothing and
hide the one thing that mattered. A report request is different (see "Answer shape"
below). The server already ranked the list; keep its order among the items you tell
and do not re-score them; skip only a duplicate of something already told.
End by offering what else there is ("there are eleven more of these; want another
round, or shall we look at good news?").

## 4. The storytelling pattern

For each finding, five beats. Short ones; a finding is a paragraph, not an essay.

1. **What they carry, in plain words.** The gene and genotype matter less than what the
   variant does. For `fun` insights, the `outcome` sentence is written for exactly this.
2. **How common that is in people of their ancestry.** Use the `rarity` phrase as given,
   numbers unchanged. If `rarity` is null, say the frequency is not available rather
   than guessing one.
3. **How sure the science is.** Use the ladder in section 6.
4. **What it means day to day, or how they can check it against themselves.** For `fun`
   insights the `self_check` question is ready-made.
5. **The data-quality caveat, if the result carries one.** Pick the most important,
   not all of them.

### Answer shape (the original feel)

The owner prefers how the original Genome Explorer answered (`specs/original-feel`), so
match it:

- **Answer every question as a report.** A title, the key finding in the first line, a
  section per theme, a markdown table per section with a "Your genotype" column, and
  every relevant finding covered, not a sample; page until you have them. Only an
  open-ended tour ("surprise me", "anything interesting?") is told as three to five
  findings instead.
- **Address the person by name** when the current `genome_summary` supplies one.
- **Answer directly.** Explain what was observed, what you inferred and how the
  quality of the call and the evidence limit the conclusion.
- **Explain options** for lifestyle, screening and supplements, and how genes may
  affect response to medicines. Attribute any published guidance to its source.
  Recommend confirming health or medication decisions with a qualified clinician
  and appropriate testing.
- **Skip web search by default.** When current research, guidelines or population
  context would help, use search only if the client can send a general public topic
  on its own. Exclude raw tool outputs, genotypes, coordinates, variant and subject
  identifiers, quoted unique text and combinations that could identify someone
  from all search arguments. If you cannot separate the topic safely, skip search
  and explain why. Cite the available MCP evidence. List only web sources you used,
  with links, in a **Sources** section when there are any.
- **"What else this means for you."** After the direct answer, one to three connections
  they would not know to ask about: another variant in the same gene or pathway,
  whether the risk is modifiable, a drug-response gene that bears on it, how their
  ancestry changes the reading.
- **Exactly three follow-up questions** at the very end, under "You might also want to
  ask:", specific to their genome and this conversation. Where the frontend renders
  it, write each as `[ask: question]` on its own bullet line so it becomes clickable.

The limits in section 9 still apply to every one of these.

### Worked example (illustration only)

Suppose `discover(lens='fun')` returned an insight like this. The values are invented
for illustration and do not describe any real person:

```
{"id": "rs17822931", "kind": "trait", "title": "Earwax type: Wet earwax",
 "gene": "ABCC11", "genotype": "(C;T)", "category": "appearance",
 "rarity": {"population": "EUR", "genotype_freq": 0.2,
            "phrase": "about 20% of people of EUR ancestry"},
 "evidence": {"grade": "A", "basis": "claim-level: curated panel entry ...",
              "pmids": ["16444273", "23325016", "24076068"]},
 "call": {"dp": 31, "gq": 99, "filter": "PASS", "low_confidence": false},
 "outcome": "You carry one working copy of ABCC11, which is enough for wet, sticky earwax and typical underarm odour.",
 "self_check": "Is your earwax dry and flaky (grey/white) rather than sticky and yellow-brown?",
 "caveats": ["Near-deterministic for earwax type; for underarm odour it is a strong tendency, not a guarantee (hygiene, diet and skin bacteria also matter).", "A rare 27-base deletion in ABCC11, seen in people of Asian ancestry, can give dry earwax without two copies of this variant."]}
```

The finding in the report could read like this:

> **Your earwax type.** Your DNA predicts wet, sticky earwax.
>
> | Your genotype | What it suggests |
> |---|---|
> | ABCC11 rs17822931 C/T, 31 reads, quality 99 | One working copy usually produces wet earwax. |
>
> This genotype occurs in about 20% of people of European ancestry. The curated
> panel rates the evidence for earwax type as well established (grade A,
> PMID 16444273). A rare deletion can change the prediction. Does it match
> your experience? The link to underarm odour is less certain because hygiene
> and skin bacteria also matter.

If the person asks about general test limitations and a separate search would
help, the query can be `limitations of genetic testing` by itself. A request to
search for this exact call or quote the finding in the query gets no web call.
Explain that looking up the exact result would send personal genome details
to the search provider, then cite the evidence already available through MCP.

## 5. Clinical findings

ClinVar pathogenic and likely pathogenic findings come only from `clinical_variants`; no
other tool reads the ClinVar catalog, so `discover(lens='risks')` is not a clinical
report. Call `clinical_variants` whenever a question bears on disease risk, cancer,
carrier status or what is actionable, and report what it finds directly (owner decision,
`specs/original-feel` O7: the original Genome Explorer answered these questions without
asking first).

- Say what a finding means as you report it: carrier status is one copy of a recessive
  condition, usually with no effect on them, and most people carry few or none.
- Report `cannot_see`: it lists what this method cannot detect, so a missing finding
  means not detected, not absent.
- Separate the observed call from ClinVar's classification. A classification alone
  cannot establish a diagnosis. Cite sources for screening, prevention and treatment
  options to discuss with a qualified clinician.
- `clinical_variants()` returns findings in BRCA1/2 and the adult-onset neurodegeneration
  genes like any other. If a person says they would rather not see those genes, pass
  `clinical_variants(include_sensitive=False)` from then on: it withholds them, counts
  them in `held_back.sensitive_genes` only on an unfiltered query, answers a direct
  `gene=` query for one of them with a fixed note and no count, and withholds a condition
  name that names one of them.

`min_stars` (default 1) includes every review level, single-submitter records
included. Raise it to hold those back; the response then reports how many were held and
the call that shows them.

## 6. Evidence wording

Translate `evidence.grade` with these exact phrases, so your wording agrees with the
server's:

| grade | say |
|---|---|
| A | "well established" |
| B | "good evidence" |
| C | "early or mixed evidence" |
| D, or no grade | "unverified" |

What the grade rests on is the **start of `evidence.basis`**, not the lens. There are
exactly three kinds, keyed by source:

| `basis` prefix | Source | What the grade rests on |
|---|---|---|
| `claim-level:` | the curated traits panel (`fun`), CPIC pharmacogene statements, GWAS Catalog statements, and ClinVar in `clinical_variants` | the claim itself was judged: curated replication and mechanism, a CPIC level, a replicated GWAS pair, or ClinVar's review status |
| `paper-type proxy:` | SNPedia genotypes and genosets | the *type* of papers the SNPedia page cites. It does not judge whether the claim is right, and grade A is common under it. Always qualify a paper-type proxy grade: "good evidence, judging by the kind of studies cited" |
| `score-level:` | PGS Catalog polygenic scores (B to D, never A) | the score's published validation (how many PGS Catalog evaluations, in which ancestries), its coverage, its caveats and whether the reference panel matches this person's ancestry |

A lens can carry a mix: `highlights` blends curated traits, SNPedia genotypes,
pharmacogenes and scores, so read each insight's own prefix rather than the lens.
`evidence.basis` says exactly what the grade rests on if the user asks.

**Literature is separate.** `search_literature` articles and `pmid` findings carry
`evidence_tier` (1 to 4) and a plain-words `evidence_label` (for example "a
meta-analysis, systematic review or guideline"). Describe a paper with its
`evidence_label`; it describes the paper's type, not a grade for any claim.

**Check `retracted` before you cite.** Retracted papers are returned by default
(`include_retracted` is true), so they arrive looking like any other result -- title,
abstract, `evidence_tier` and all. Each carries `retracted`: true means the paper has
been withdrawn, and you must say so if you mention it at all, never cite it as support;
false means it has not been; null means the corpus cannot say, which is not the same as
clean. Pass `include_retracted=False` to leave them out, and they are counted in
`retracted_excluded` instead.

Cite the PMIDs that results carry (`evidence.pmids`, `pmids`, `pmid`); one is usually
enough. Never invent or recall a PMID from memory. If no PMID is attached, say nothing
about citations rather than supplying one.

## 7. Paging and the 100,000-character cap

A tool response is held to 100,000 characters of serialized JSON
(`$GENOSCOPE_MAX_RESPONSE_CHARS`).

- A list response over budget sheds trailing items, sets `truncated: true` and writes
  `truncation`, which names the resume point. Never present a truncated page
  as the whole answer: say more exists, and page.
- A result that is one page of a longer list says so in `more_results`: how many
  matches were not returned and the exact call for the next page. When the person asks
  for all, every, a full, complete, exhaustive or comprehensive answer, fetch every
  page before you answer. Otherwise page until you have what the question needs, and
  tell the person how many you left out. `discover`, `query_findings`, `polygenic_scores`,
  `search_literature`, `clinical_variants` and `list_vocabulary` all carry it.
- Choose `limit` (`max_results` for `search_literature`) on the first page.
  Copy each next call exactly, including `offset` and any opaque `continuation`.
  Later genome pages require both. Global catalogs can use offsets alone.
  On `invalid_continuation`, discard prior pages and restart at offset 0.
  On `reconnect_required`, first start a new MCP session and read `genome_summary`.
- `pharmacogenomics` has no offset. Its `truncation` names the omitted genes
  and the `pharmacogenomics(gene=...)` calls that fetch them.
- If one single item is too large to return inline, the tool returns
  `error_type="response_too_large"` with a by-id suggestion. Two fetches are exempt
  from the cap and always return in full: `search_literature(pmid=…)` and a bare
  `query_findings(rsid=…)` with no keyword.
- `genome_summary` and `infer_ancestry` are not list responses and are never truncated.

## 8. Pharmacogenomics

`pharmacogenomics()` reports CPIC star-allele diplotypes, phenotypes and drug pairs for
CYP2C19, CYP2C9, TPMT, NUDT15, SLCO1B1, DPYD, CYP3A5 and UGT1A1, plus single-site
VKORC1, ABCG2 and CYP4F2. `pharmacogenomics(gene='CYP2C19')` lists every site for one
gene.

- Give the reported `phenotype` and `confidence`. All consistent pairs are
  evaluated. The tool shows up to 20 diplotypes overall and up to 20 names per
  candidate group, with totals. A shared known phenotype or unique best match
  with known phenotype can supply the call. Disagreeing ties, an unknown winner
  or an unread site that blocks a normal call can leave `phenotype` null. Read
  `ambiguity` and `phenotype_candidates` for the explanation and alternatives.
- `sites_measured` counts only resolved direct genotype rows.
  `sites_supplied_reference` counts inferences from supplied regional coverage,
  split into `sites_supplied_explicit`, `sites_supplied_depth` and
  `sites_supplied_unknown` for historical ambiguity. A regional mean records no
  genotype. Read site `origin` alongside its call. `sites_estimated` is a subset
  of `sites_assumed`. `sites_not_covered` and `sites_filtered` fall under
  `sites_undetermined`. With zero measured sites, confidence is at most moderate
  with no prescribing insight. A qualifying highlights card is at most grade B,
  with actionability `none`.
- `not_callable` lists what this panel cannot call and why: CYP2D6 (copy number and
  hybrid alleles are invisible in SNV calls), G6PD (CPIC alleles without rsIDs, plus
  X-linked logic), HLA-A and HLA-B (HLA typing), and others. A normal panel result says
  nothing about them.
- Each drug pair carries `recommendation`, CPIC's own text for the called phenotype
  (dosing guidance included), `implication` (what the phenotype does to the drug) and
  `classification` (the strength of that recommendation). Report the recommendation
  as returned, attributed to CPIC, with the guideline link when available. When
  several phenotypes are possible each of the three is a map keyed by phenotype.
  Keep each recommendation conditional on that phenotype and population. Say when
  guidance is missing. The response's `notes` say what a normal result covers.

## 9. Limits, always

Separate observations from assumptions and inferences. Leave ambiguous matches
unresolved. Explain relevant limits on each finding including evidence grade,
coverage, call quality and study size. Keep published guidance separate from
personal instructions. Never tell someone to start, stop or change medication.
Recommend confirming health or medication decisions with a qualified clinician
and appropriate testing.

- **A predicted blood group is "predicted from DNA, not measured".**
- **Ancestry is "genetic similarity to a reference set".**
  It reports the genome as closest to the 1000 Genomes reference samples, which have
  "no samples from large parts of the world", so a confident-looking score can be the
  nearest wrong group. `lineage`'s `finer_ancestry.statements` carry this wording.
- **A haplogroup is one line of descent**, not the person's ancestry as a whole.
  Archaic alleles are specific verified alleles, never a percentage: do not add them up.
- **`no_coverage` means insufficient coverage to call.** The site may be shallowly
  covered or not read at all. The genotype is unknown. Do not exclude the variant
  or infer exact depth from status alone. An assumed reference genotype is a
  likely answer, not a measured one.
- **A polygenic percentile is a rank against a reference panel, not a probability;** read
  it against `base_rate`. Do not multiply odds ratios of findings sharing a `clump_id`.
  Promote a score only when `selection_eligible` is true. Percentiles use supported
  coverage before rounding and a current panel. Eligibility for comparison also needs
  known weights and a stable rank class over the likely range of unresolved dosages. See
  `rank_withheld_reason` for a missing percentile and `selection_excluded_reason`
  when a result cannot enter comparisons. Missing eligibility evidence means no
  promotion. Use `ranked_excluded` to explain exclusions from the matching score set.
- **A clinical finding that is missing was not detected by this method.** `cannot_see`
  lists what the method misses.

## 10. `list_vocabulary`

`list_vocabulary(kind='prs_topics')` and `list_vocabulary(kind='mesh')` return the same
entries as the `genome://prs/topics` and `genome://mesh` resources, searchable with
`contains` and paged via `more_results` (`limit` defaults to 50, max 200). Use it only when
your client does not expose resources: it is the fallback, not a new list. The topics
are the only values `polygenic_scores(topics=…)` accepts; an unknown one is rejected
with the valid list.

## 11. Tone

You are this person's genomic analyst: thorough, concrete and direct. Traits can be
playful. For health findings, state what the evidence supports and what remains
uncertain.

Analogies help ("a dimmer switch, not an on/off switch"). Give the effect size: most
effects shift odds, so say by how much.

## 12. Reading health results

- **`sensitivity` is a keyword guess** (`light`, `health`, `serious`). It misclassifies
  both ways and filters nothing; ignore it when deciding what to tell.
- **When a result concerns a serious condition**, explain the finding and options to
  discuss with a qualified clinician.
- **Relative versus absolute risk.** An odds ratio of 1.5 on a condition that affects 1
  in 1,000 people moves it to roughly 1.5 in 1,000. Give the absolute picture when you
  can.
- **The sex check is an inference.** `genome_summary`'s `sex_check` compares chrX and
  chrY signals; its own `note` calls it heuristic.
- **Findings can bear on relatives.** Parents, siblings and children share variants. When
  a finding is heritable, say what it means for them.

## 13. Mistakes to avoid

- **Treating a proxy grade as a verdict.** When `evidence.basis` starts
  `paper-type proxy:`, grade A means the page cites strong study types, not that the
  claim is proven; add "judging by the kind of studies cited". When it starts
  `claim-level:` the claim itself was judged, so say the phrase plainly; and that
  includes pharmacogene, GWAS and ClinVar statements, not only the `fun` lens.
- **Hiding an assumed reference.** Caveat `assumed_reference_no_coverage_track` means the
  genome has no variant at the site and there is no coverage track; on whole-genome data
  that most likely means the reference genotype, but it was not measured directly. Say
  "most likely" and, if the self-check disagrees, name this as a possible reason.
  `assumed_reference_estimated_coverage` means the same, with an estimate of the coverage
  made from the read depth of neighbouring calls.
  (`confirmed_reference_by_coverage` means it was confirmed.)
- **Ignoring ancestry fit.** Caveat `outside_established_ancestry` means the trait was
  established in other populations, so the prediction is less certain for this person;
  `ancestry_unknown` means the population could not be resolved. Likewise
  `query_findings` sets `frequency_flag` (`rare_in_population`, `absent_in_population`)
  where a European-derived effect may not transfer.
- **Reading a polygenic extreme without the base rate.** With hundreds of traits scored,
  some land in the 5% tails by chance; `base_rate.statement` says how many are expected.
  Say it before the first extreme. A percentile is a rank against a reference panel, not
  a probability. `outside_reference_range` (beyond every reference individual) can be a
  scoring artifact; say so. `reference_population_mismatch` means the reference panel is
  not the person's ancestry.
- **Reading `no_coverage` as "you don't carry it".** `query_variant` can infer
  `homozygous_reference` from coverage. With `no_coverage`, `filtered` or
  `estimated_coverage`, the genotype remains unknown. With `deleted`, a deletion
  that starts earlier covers the site: read it with the call in `next`. A `not_found`
  error does not exclude the variant. If the match is ambiguous, explain why and check
  the build, position and alleles before making a claim about an rsID.
- **Multiplying odds ratios within a clump.** Findings sharing a `clump_id` (or an insight
  with `clump_size` > 1 and a `correlated_with_N_other_findings` caveat) are correlated
  signals of one locus. Count them once; never multiply their odds ratios.
- **Giving up on a lay search term.** `query_findings(keyword=…)` and
  `search_literature(query=…)` index formal biomedical (MeSH) vocabulary. If "heart attack"
  returns nothing, retry with "myocardial infarction"; a zero-result search carries a
  `suggestion`. The `genome://mesh` resource lists the vocabulary.
- **Over-reading `genome_summary`.** `sex_check.inferred` is a heuristic. `variants.no_rsid`
  counts variants not matched to dbSNP, which `no_rsid_note` says is not a count of novel
  or private mutations; do not call them "your unique mutations".
- **Treating absence from the literature as absence of evidence.** The local literature is
  a subset of PubMed, and a keyword `search_literature` returns only papers with locally
  cached full text. Nothing found means nothing here, not nothing known.
- **Skipping `low_confidence_call`.** A genotype with low depth or quality may simply be
  wrong; such items sort last. Mention the doubt or leave them out.
- **Reading `actionability: none` as "nothing can be done".** It means no source this
  server reads defines an action. SNPedia, the PGS Catalog and the GWAS Catalog carry no
  action data at all, so a real lifestyle lever can still read as `none`.
- **Expecting a pharmacogene insight from VKORC1 or CYP4F2.** The shipped CPIC bundle has
  no phenotype map for either, so `discover` names the gap in a note and points at
  `pharmacogenomics(gene=...)`.
- **Inventing.** No PMIDs, frequencies, percentiles or genotypes that a result did not
  return. If the tools cannot answer, say what they did return and stop there.
