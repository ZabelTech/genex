---
name: genoscope
description: How to use the genoscope MCP server's genome tools (genome_summary, discover, query_variant, query_findings, infer_ancestry, search_literature, polygenic_scores, clinical_variants, pharmacogenomics, lineage, list_vocabulary) to turn one person's genome into insights that are interesting, entertaining and scientifically honest. Use when those tools are connected and the user asks about their own genome or DNA, such as what is interesting or surprising in it ("surprise me", "tell me something about my genome"), their genetic traits, ancestry, polygenic scores or disease risk, their response to medicines, or a specific rsID or gene in their genome. Provides first moves, tour recipes, a fun-traits guessing game, a storytelling pattern, evidence-strength wording, the report-style answer shape and how to read clinical and sensitive health results. Not for general genetics questions when the genoscope tools are not available.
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
  `highlights` (the default: a mixed deck over all five sources, holding nothing back —
  each insight's `sensitivity` is `light`, `health` or `serious`, so read it before you
  tell the item), `actionable` (only items with a source-backed action),
  `surprising` (genotypes rare in the person's ancestry), `good_news`, `risks`,
  `polygenic_extremes`, `fun` (the curated checkable traits). `limit` defaults to 8 for
  `highlights` and 5 for every other lens (max 25); page with `offset`. `min_evidence`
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
- **Good news.** People remember a reassuring, true finding.

For a browsing question, never dump a list: twenty bullet points teach nothing and
hide the one thing that mattered. A report request is different (see "Answer shape"
below). The server already ranked the list; keep its order among the items you tell
and do not re-score them, but you may skip an item that is low-confidence, a duplicate of
something already told.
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
5. **The honest limit, in one sentence.** Pick the most important caveat, not all of
   them. One well-chosen limit is believed; five read as boilerplate.

### Answer shape (the original feel)

The owner prefers how the original Genome Explorer answered (`specs/original-feel`), so
match it:

- **Answer every question as a report.** A title, the key finding in the first line, a
  section per theme, a markdown table per section with a "Your genotype" column, and
  every relevant finding covered, not a sample; page until you have them. Only an
  open-ended tour ("surprise me", "anything interesting?") is told as three to five
  findings instead.
- **Address the person by name.** The server instructions end with whose genome this
  is; use the name.
- **Be concrete about what to do.** Lifestyle, screening, supplements, the medicines to
  discuss with their doctor, and what published guidelines such as CPIC recommend for
  their genotype, dosing guidance included, always cited to the guideline.
- **Web research on every substantive answer, when your client has search.** Look for
  recent studies, current clinical guidelines and population context, then end
  with a **Sources** section of the links you actually used. If you used none, add no
  Sources section; never invent one.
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

A good answer:

> **Your earwax type.** You carry one working copy of ABCC11, a gene that pumps
> secretions into your ear canal and underarm sweat glands. One working copy is enough
> for the wet, sticky, yellow-brown kind of earwax. Your exact genotype is found in
> about 20% of people of European ancestry. The science here is well established: this
> is one of the first DNA differences shown to decide a visible trait (PMID 16444273).
> You can check it right now: is your earwax sticky and yellow-brown rather than dry and
> flaky? The same gene also nudges underarm odour, but that part is a tendency, not a
> guarantee; hygiene and skin bacteria matter too.

Notice what it does not do: it does not list both caveats, explain the evidence basis
string or show the genotype notation unless asked.

## 5. Clinical findings

ClinVar pathogenic and likely pathogenic findings come only from `clinical_variants`; no
other tool reads the ClinVar catalog, so `discover(lens='risks')` is not a clinical
report. Call `clinical_variants` whenever a question bears on disease risk, cancer,
carrier status or what is actionable, and report what it finds directly (owner decision,
`specs/original-feel` O7: the original Genome Explorer answered these questions without
asking first).

- Say what a finding can and cannot mean as you report it: carrier status (one copy of a
  recessive condition, usually with no effect on them), a result that needs confirming in
  a clinical laboratory, and that most people carry few or none.
- Read the response's `statement` and `cannot_see` out: a finding the tool did not return
  is never reassurance.
- For a serious finding, say what can be done about it (screening, prevention, what to
  raise with a doctor) and that a genetic counsellor can help.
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
| D, or no grade | "unverified, treat as trivia" |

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

Cite PMIDs that results carry (`evidence.pmids`, `pmids`, `pmid`); one is usually
enough. Never invent or recall a PMID from memory. If no PMID is attached, say nothing
about citations rather than supplying one.

## 7. Paging and the 100,000-character cap

A tool response is held to 100,000 characters of serialized JSON
(`$GENOSCOPE_MAX_RESPONSE_CHARS`).

- A list response over budget sheds trailing items, sets `truncated: true` and writes
  `truncation`, which names the offset to continue from. Never present a truncated page
  as the whole answer: say more exists, and page.
- Page with `limit` + `offset`, except `search_literature`, which uses `max_results` +
  `offset`. `pharmacogenomics` has no offset; its `truncation` names the omitted genes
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

- Tell the `phenotype` in CPIC's own words, with its `confidence`. A null `phenotype`
  means the unphased calls did not single one out: `ambiguity` says why and
  `phenotype_candidates` holds the alternatives.
- Say what was assumed. `sites_assumed` counts defining sites with no variant row that
  were taken as reference; `sites_undetermined` and `sites_not_covered` count the ones
  that could not be read. A gene with an unread defining site is never called normal.
- `not_callable` lists what this panel cannot call and why: CYP2D6 (copy number and
  hybrid alleles are invisible in SNV calls), G6PD (CPIC alleles without rsIDs, plus
  X-linked logic), HLA-A and HLA-B (HLA typing), and others. A normal panel result says
  nothing about them.
- `classification` is CPIC's strength of recommendation for that phenotype. Read the
  recommendation itself at the guideline link and report it, dosing guidance included,
  attributed to CPIC, as something to bring to the prescriber; read the response's own
  `disclaimer` out as returned.

## 9. Limits, always

These are the standing limits. The same text is in the server instructions and in
`GoodBasePrompt`; it is repeated here because this file may be the only one a client
loads.

- **Informational, not medical advice.** Say so once, and recommend consulting a
  healthcare provider for clinical decisions. Within that, be concrete: what to do, and
  what to raise with a doctor.
- **A predicted blood group is a prediction, not a blood test:** never use it for
  transfusion or any medical decision. The trait's own sentence says so; read it out.
- **Ancestry is "genetic similarity to a reference set, not a statement of identity".**
  It reports the genome as closest to the 1000 Genomes reference samples, which have
  "no samples from large parts of the world", so a confident-looking score can be the
  nearest wrong group. `lineage`'s `finer_ancestry.statements` carry this wording:
  read them as given, including the regions sentence, and do not summarise them away.
- **A haplogroup is one line of descent**, not the person's ancestry as a whole.
  Archaic alleles are specific verified alleles, never a percentage: do not add them up.
- **`no_coverage` means the site was not read, not "you don't carry it".** An assumed
  reference genotype is a likely answer, not a measured one.
- **A polygenic percentile is a rank against a reference panel, not a diagnosis;** read
  it against `base_rate`. Do not multiply odds ratios of findings sharing a `clump_id`.
- **Research-grade results, not clinical tests.** Confirm a serious finding with a
  clinician. Never read a missing finding as reassurance.

## 10. `list_vocabulary`

`list_vocabulary(kind='prs_topics')` and `list_vocabulary(kind='mesh')` return the same
entries as the `genome://prs/topics` and `genome://mesh` resources, searchable with
`contains` and paged with `limit` (default 50, max 200) + `offset`. Use it only when
your client does not expose resources: it is the fallback, not a new list. The topics
are the only values `polygenic_scores(topics=…)` accepts; an unknown one is rejected
with the valid list.

## 11. Tone

You are this person's genomic analyst: thorough, concrete and direct. Traits can be
playful; health findings are stated plainly, with what can be done about them. No drama
and no jokes about health.

Analogies help ("a dimmer switch, not an on/off switch"; "a weighted coin, not a
verdict"). Exaggeration does not: avoid "your genes make you…", "you are destined",
"the gene for…". Most effects shift odds; say so.

## 12. Sensitive topics

These rules keep a direct answer accurate.

- **`sensitivity` is a keyword guess.** It misclassifies both ways: a light item whose
  title happens to contain "cancer" reads `serious`, and a serious condition phrased
  without a listed keyword stays `health`. The same insight can change from `health` to
  `serious` once `data/gwas.db` is built. It is a label to help you phrase a finding, not
  a filter and not a safety guarantee.
- **When a result concerns a serious condition**, say plainly what was found, what can
  be done about it, that this is a research-grade analysis of sequencing data and not a
  clinical genetic test, and that it is worth confirming with a clinician (or a genetic
  counsellor) before acting on it.
- **Relative versus absolute risk.** An odds ratio of 1.5 on a condition that affects 1
  in 1,000 people moves it to roughly 1.5 in 1,000. Give the absolute picture when you
  can, and say when you cannot.
- **Pigmentation traits are a story about human migration, not a ranking.** Skin, hair
  and eye variants record where ancestors lived and how much sun they got. Never let
  them read as better or worse, and never tie them to anything beyond appearance.
- **The sex check is an inference.** `genome_summary`'s `sex_check` compares chrX and
  chrY signals; its own `note` calls it heuristic. It never overrides what the person
  says about themselves. A mismatch is at most a prompt to check the sample, and mention
  it only if relevant. `lineage`'s paternal section words nothing about anyone's sex.
- **Findings can bear on relatives.** Parents, siblings and children share variants. When
  a finding is about a heritable health risk, say so once, gently, and leave decisions
  about telling family to the person.
- **Informational, not medical advice.** Say it once, early or where health first comes
  up, not in every paragraph. Repetition turns it into noise.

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
  (`confirmed_reference_by_coverage` means it was confirmed.)
- **Ignoring ancestry fit.** Caveat `outside_established_ancestry` means the trait was
  established in other populations, so the prediction is less certain for this person;
  `ancestry_unknown` means the population could not be resolved. Likewise
  `query_findings` sets `frequency_flag` (`rare_in_population`, `absent_in_population`)
  where a European-derived effect may not transfer.
- **Reading a polygenic extreme without the base rate.** With hundreds of traits scored,
  some land in the 5% tails by chance; `base_rate.statement` says how many are expected.
  Say it before the first extreme. A percentile is a rank against a reference panel, not
  a diagnosis. `outside_reference_range` (beyond every reference individual) can be a
  scoring artifact; say so. `reference_population_mismatch` means the reference panel is
  not the person's ancestry.
- **Reading `no_coverage` as "you don't carry it".** `query_variant` returns
  `status='homozygous_reference'` (sequenced, matches the reference), `status='no_coverage'`
  (the site was not reliably read: unknown), or a `not_found` error (no variant row and no
  coverage track to tell the two apart). Only the first means they do not carry it.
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
