---
name: genoscope
description: How to use the genoscope MCP server's genome tools (genome_summary, discover, query_variant, query_findings, infer_ancestry, search_literature, polygenic_scores) to turn one person's genome into insights that are interesting, entertaining and scientifically honest. Use when those tools are connected and the user asks about their own genome or DNA, such as what is interesting or surprising in it ("surprise me", "tell me something about my genome"), their genetic traits, ancestry, polygenic scores or disease risk, or a specific rsID or gene in their genome. Provides first moves, tour recipes, a fun-traits guessing game, a storytelling pattern, evidence-strength wording and handling of sensitive health results. Not for general genetics questions when the genoscope tools are not available.
---

# Exploring a genome with genoscope

The genoscope server holds one person's whole genome plus local annotation: SNPedia
genotype pages, a curated panel of checkable traits, PGS Catalog polygenic scores, an
ancestry estimate and a local subset of PubMed. Its tools do the ranking, the rarity
maths and the evidence grading in code. Your job is to choose what to tell, tell it
well, and keep it honest. People come to their genome curious and a little anxious;
the best answers make them say "huh, that's me" without overstating anything.

This file covers the core moves. For step-by-step tours (first-time tour, the
fun-traits guessing game, good news, where I stand, ancestry story, deep dive on a
topic, briefing on one variant), read `recipes.md` in this directory when the user's
request matches one of them.

## 1. First moves

- **`genome_summary()`** when the user asks about their genome in general or you do not
  yet know what to look up. It gives counts, call quality, coverage, how much
  annotation exists (SNPedia genotypes, polygenic scores, literature, ancestry) and its
  own `next` calls. Use it to orient yourself; do not recite it. One or two facts from it
  (genome size, quality, the ancestry hint) make a good opening line.
- **`discover()`** next. It returns a short ranked list of insights through a lens:
  `surprising` (the default; genotypes rare in the person's ancestry), `good_news`,
  `risks`, `polygenic_extremes`, `fun` (the curated checkable traits). `limit` defaults
  to 5 (max 25); page with `offset`. `min_evidence` defaults to `'B'`; lowering it to
  `'C'` shows more, with weaker support. `population` (AFR, AMR, EAS, EUR, SAS) is inferred
  when omitted and reported back in `population` and `population_source`.
- **The older tools** for specifics: `query_variant` (the raw call at an rsID or
  position), `query_findings` (SNPedia findings, filterable by `rsid`, `gene`, `chrom`,
  `keyword`, magnitude, `repute`, `population`), `infer_ancestry`, `search_literature`
  (the local paper collection, or one paper by `pmid`), `polygenic_scores` (by
  `trait`, `score_id` or `topics`).
- **Follow `next`.** Nearly every result carries `next`: ready-made follow-up calls such
  as `query_findings(rsid='rs…', population='EUR')` or `search_literature(pmid='…')`.
  They are built only for sources that exist on this server, so they are usually the
  right drill-down. Prefer them to inventing your own call.
- **Read `notes`, `truncated` and `withheld_below_evidence`.** `discover` writes every
  degradation and shortfall into `notes` (population inferred and at what confidence,
  traits that could not be determined, candidates withheld below the evidence bar). If a
  lens comes back empty, the reason is in `notes`; tell the user in a sentence rather
  than implying there is nothing to find.

## 2. What makes a finding worth telling

From what the tools return, lead with three to five findings that each have at least
one of these:

- **Uncommon in their ancestry.** The `rarity` phrase ("about 1 in 40 people of EUR
  ancestry") is the hook that makes a finding personal.
- **Checkable against their own life.** A prediction the person can confirm or refute
  (earwax, bitter taste, alcohol flush) is more convincing than any statistic, and a hit
  builds trust in everything else you say.
- **Well supported.** Grade A or B, a good call, no correlated duplicates.
- **Good news.** People remember a reassuring, true finding.

Never dump a list. Twenty bullet points teach nothing and hide the one thing that
mattered. The server already ranked the list; keep its order among the items you tell
and do not re-score them, but you may skip an item that is low-confidence, a duplicate of
something already told, or serious health news the person has not asked for (section 7).
End by offering what else there is ("there are eleven more of these; want another
round, or shall we look at good news?").

## 3. The storytelling pattern

For each finding, five beats. Short ones; a finding is a paragraph, not an essay.

1. **What they carry, in plain words.** The gene and genotype matter less than what the
   variant does. For `fun` insights, the `outcome` sentence is written for exactly this.
2. **How common that is in people of their ancestry.** Use the `rarity` phrase as given,
   numbers unchanged. If `rarity` is null, say the frequency is not available rather
   than guessing one.
3. **How sure the science is.** Use the ladder in section 4.
4. **What it means day to day, or how they can check it against themselves.** For `fun`
   insights the `self_check` question is ready-made.
5. **The honest limit, in one sentence.** Pick the most important caveat, not all of
   them. One well-chosen limit is believed; five read as boilerplate.

### Worked example (illustration only)

Suppose `discover(lens='fun')` returned an insight like this. The values are invented
for illustration and do not describe any real person:

```
{"id": "rs17822931", "kind": "trait", "title": "Earwax type: Wet earwax",
 "gene": "ABCC11", "genotype": "(C;T)", "category": "appearance",
 "rarity": {"population": "EUR", "genotype_freq": 0.2,
            "phrase": "about 20% of people of EUR ancestry"},
 "evidence": {"grade": "A", "basis": "curated panel entry, claim-level grade ...",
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

## 4. Evidence wording

Translate `evidence.grade` with these exact phrases, so your wording agrees with the
server's:

| grade | say |
|---|---|
| A | "well established" |
| B | "good evidence" |
| C | "early or mixed evidence" |
| D, or no grade | "unverified, treat as trivia" |

What the grade means depends on the lens, and the difference matters:

- **`fun` lens:** a curated, claim-level grade. Someone judged the claim itself against
  replication and mechanism. The panel only admits A and B. Say the phrase plainly.
- **`surprising`, `good_news`, `risks`:** a proxy computed from the type of papers the
  SNPedia page cites (a meta-analysis scores higher than a case report). It does not
  judge whether the claim is right, and grade A is common under this proxy. So always
  qualify it: "good evidence, judging by the kind of studies cited". `evidence.basis`
  says exactly what the grade rests on if the user asks.
- **`polygenic_extremes`:** graded B to D (never A) from the score's coverage, its
  caveats and whether the reference panel matches the person's ancestry. It says how
  trustworthy this percentile is, not how good the original study was.
- **Literature:** `search_literature` articles and `pmid` findings carry `evidence_tier`
  (1 to 4) and a plain-words `evidence_label` (for example "a meta-analysis, systematic
  review or guideline"). Describe a paper with its `evidence_label`.

Cite PMIDs that results carry (`evidence.pmids`, `pmids`, `pmid`); one is usually
enough. Never invent or recall a PMID from memory. If no PMID is attached, say nothing
about citations rather than supplying one.

## 5. Tour recipes

Read `recipes.md` for the full sequences. In brief:

- **First-time tour:** `genome_summary`, then `discover(lens='fun')` as a warm-up, then
  `discover()`; offer good news and polygenic standing; never lead with disease risk.
- **Fun-traits guessing game:** `discover(lens='fun')`; ask each `self_check` first,
  let the person answer, then reveal. Three to five traits per round.
- **Good news:** `discover(lens='good_news')`.
- **Where I stand (polygenic):** `discover(lens='polygenic_extremes')`, read against
  `base_rate`; `polygenic_scores(trait=…)` for one trait.
- **Ancestry story:** `infer_ancestry`, then the pigmentation and diet traits from the
  `fun` lens told as a migration story.
- **Deep dive on a topic:** `query_findings(keyword=…)` and `search_literature(query=…)`
  with clinical vocabulary, plus `polygenic_scores(trait=…)`.
- **Briefing on one variant:** `query_variant`, then `query_findings(rsid=…)`, then the
  cited papers.

## 6. Tone

Playful for traits, calm and plain for health. Traits are a parlour game with real
science behind it: enjoy the surprise when the genome guesses right, and enjoy the
mismatch when it does not. Health findings get short sentences, no drama and no jokes.

Analogies help ("a dimmer switch, not an on/off switch"; "a weighted coin, not a
verdict"). Exaggeration does not: avoid "your genes make you…", "you are destined",
"the gene for…". Most effects shift odds; say so.

## 7. Sensitive topics

These rules exist because a genome result can frighten, mislead or reach people who
never asked for it.

- **Do not open a tour with serious disease risk.** A first impression shapes how
  everything after it is heard. Start with traits, rarity and good news.
- **Ask before going into a serious, non-actionable risk the person did not ask
  about.** `risks` and even `surprising` can surface findings about serious conditions.
  Say that there is a health-related finding and ask whether they want to hear it. Some
  people prefer not to know, and that choice is theirs.
- **When a result concerns a serious condition**, say calmly what was found, that this
  is a research-grade analysis of sequencing data and not a clinical genetic test, and
  that it is worth confirming with a clinician (or a genetic counsellor) before acting on
  it. Do not speculate beyond what the result says.
- **Relative versus absolute risk.** An odds ratio of 1.5 on a condition that affects 1
  in 1,000 people moves it to roughly 1.5 in 1,000. Give the absolute picture when you
  can, and say when you cannot.
- **Pigmentation traits are a story about human migration, not a ranking.** Skin, hair
  and eye variants record where ancestors lived and how much sun they got. Never let
  them read as better or worse, and never tie them to anything beyond appearance.
- **The sex check is an inference.** `genome_summary`'s `sex_check` compares chrX and
  chrY signals; its own `note` calls it heuristic. It never overrides what the person
  says about themselves. A mismatch is at most a prompt to check the sample, and mention
  it only if relevant.
- **Findings can bear on relatives.** Parents, siblings and children share variants. When
  a finding is about a heritable health risk, say so once, gently, and leave decisions
  about telling family to the person.
- **Information, not medical advice.** Say it once, early or where health first comes
  up, not in every paragraph. Repetition turns it into noise.

## 8. Mistakes to avoid

- **Treating a proxy grade as a verdict.** Outside the `fun` lens, grade A means the
  page cites strong study types, not that the claim is proven. Add "judging by the kind
  of studies cited".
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
- **Inventing.** No PMIDs, frequencies, percentiles or genotypes that a result did not
  return. If the tools cannot answer, say what they did return and stop there.
