# genoscope tour recipes

Each recipe is a short sequence of calls and what to do with the output. They assume
the answer shape, evidence wording and cost order
in `SKILL.md`. Adapt freely: if the user steers, follow them, and use the `next` calls
results offer.

Answer directly. Separate observations from assumptions and inferences. Keep
ambiguous matches unresolved and explain the evidence grade, coverage and call
quality for each finding. Cite the PMIDs supplied with it. Recommend confirming
health or medication decisions with a qualified clinician and appropriate testing.

Skip web search by default. Use search only if a general public topic would help
and the client can send it on its own. Exclude raw tool outputs, genotypes,
coordinates, variant and subject identifiers, quoted unique text and combinations
that could identify someone from all search arguments. If you cannot separate the
topic safely, skip search and explain why. Cite the evidence already available
through MCP and put links you used from the web in a **Sources** section.

- If general context would answer a separate question, `limitations of genetic testing`
  is a public topic query on its own.
- If asked to look up an exact call and quote the report in the search, make no web
  call. Explain that searching for the exact result would send personal genome
  details to the search provider.

On `reconnect_required`, start a new MCP session and read the current
`genome_summary` before restarting the query. On `invalid_continuation`, discard
earlier pages and restart at offset 0. If results are truncated, follow the
provided continuation or named detail calls before claiming a complete report.

## First-time tour

For "what's interesting about my genome", "surprise me", or a first conversation.

1. `genome_summary()`. Pick one or two orienting facts: how many variants were called,
   whether call quality looks good (`call_quality.mean_dp`, `mean_gq`), the ancestry
   hint in `annotation.ancestry`. Skip the rest unless asked. If `notes` says a source
   is missing (no polygenic scores, no literature), adjust the plan quietly.
2. `discover(lens='fun', limit=3)`. Open with something checkable and harmless; play it
   as a mini guessing game (see below) or simply tell two of them.
3. `discover()`, the default `highlights` lens: a mixed deck of traits, rare genotypes,
   pharmacogenes, good news and polygenic extremes. It holds nothing back. Tell every
   item with the five beats; a serious one plainly, with what can be done about it.
4. Offer the next steps in one line: good news, where they stand on polygenic scores,
   their ancestry story, deep ancestry, their pharmacogenes, or more traits. Let them
   choose.

## Fun-traits guessing game

The panel holds 21 curated, replicated entries: 16 single-SNP traits (earwax type, eye
colour, violet scent, two alcohol-flush variants, freckles, hair thickness, two skin
pigmentation variants, asparagus smell, sprint muscle, androstenone smell, hair curl,
blond hair, quinine bitterness, photic sneeze) and 5 multi-site models (ABO blood group,
red hair, lactase persistence, PTC bitterness, FUT2 secretor status and its norovirus
resistance), graded A or B at claim level.

1. `discover(lens='fun', limit=5)`. Hold the results back. Note that the `title` and
   `outcome` give the answer away, so do not show them yet.
2. For each trait (three to five per round), ask the `self_check` question and wait for
   the person's answer. Asking first matters: a prediction checked after the fact is
   far more convincing than one read out and nodded along to.
   - Read the trait's `caveats` before asking. Some curated caveats say the self-check is
     weak (for example the sprint-muscle ACTN3 trait has no reliable self-check, and the
     violet-scent check is indirect). Frame those as curiosities, not tests.
3. Reveal: the `outcome` sentence, the `rarity` phrase, the grade ("well established" for
   A, "good evidence" for B), and the one caveat that matters most.
4. Treat a mismatch as interesting, not as a failure. The honest explanations, in order of
   how often they apply:
   - **The trait is only shifted, not decided.** Many panel traits (asparagus smell,
     quinine bitterness, blond hair, hair curl) move the odds; plenty of people go the
     other way. The curated caveats usually say how strong the effect is.
   - **An assumed reference.** With caveat `assumed_reference_no_coverage_track` or
     `assumed_reference_estimated_coverage`, the genome simply has no variant at that site;
     on whole-genome data that most likely means the reference genotype, but it was not
     measured directly.
   - **Other variants not tested.** A single-SNP trait reads one site; the multi-site
     models read several and can come back with no outcome at all rather than guess.
     Several caveats name other variants or genes that also matter (further
     lactase-persistence variants in East African and Arabian populations, MC1R for
     freckles, a second FUT2 variant in East Asians).
   - **Ancestry fit.** `outside_established_ancestry` means the trait was established in
     other populations, so the prediction is weaker here.
   - **A low-confidence call** (`low_confidence_call`): the genotype itself may be wrong.
5. The ABO blood group entry is predicted from DNA, not measured: treat a mismatch with
   the person's donor card as the prediction being wrong, not the card.
6. Keep score lightly if the person enjoys it. For each new round, copy the exact
   call from `more_results`, including `offset` and `continuation`. Stop when it is absent.
   If `notes` says some traits could not be determined, say so once ("two traits could
   not be read from your data") rather than skipping silently.
7. A curious person may want the raw call: the insight's `next` offers
   `query_variant(chrom=…, pos=…)` for a real call and `search_literature(pmid=…)` for a
   cited paper in the local collection. An assumed reference has no `query_variant` entry,
   because there is no row to show.

## Good news

1. `discover(lens='good_news')`. These are genotypes and genotype combinations (genosets)
   that SNPedia's editors rate Good, with magnitude 1 or more.
2. Tell every one with the five beats, in a table when there are several. Their `evidence.basis` starts
   `paper-type proxy:`, so add "judging by the kind of studies cited" to the evidence
   phrase. "Good" is an editor's rating, so say "rated favourable" rather than
   "protective" unless the content says protective.
3. If an item has `clump_size` > 1, it stands for several correlated findings at one
   locus; tell it once.
4. Drill into one the person likes with its `next` (`query_findings(rsid=…)` for the
   SNPedia text, `query_findings(genoset=…)` for a genoset's own page,
   `search_literature(pmid=…)` for the best cited paper).

## Where I stand (polygenic)

1. `discover(lens='polygenic_extremes')`. Start with `base_rate.statement` in your own
   words: of the traits scored, some sit in the top or bottom 5% by chance alone, and
   about `base_rate.expected_in_tails` would be expected for anyone. Being extreme on a
   few traits is normal.
2. Then tell every extreme, in a table. The `rarity` phrase gives the standing ("higher than
   about 97% of EUR reference individuals"); it is a rank against a reference panel,
   not a probability or a measurement of the trait. For a disease score, give the
   relative risk the score's validation reports, where it has one.
3. These grades are `score-level:`: they rest on the score's published validation (how
   many PGS Catalog evaluations, in which ancestries), its coverage, its caveats and
   whether the reference panel matches this person's ancestry. They say nothing about
   how good the original study of the trait was.
4. Caveats to watch: `outside_reference_range` (beyond every reference individual, which
   can be a scoring artifact), `reference_population_mismatch` (the reference panel is not
   their ancestry), `low_coverage`, `no_published_evaluation`,
   `not_evaluated_in_population`, `n_other_scores_for_this_trait=K` (other published
   scores for the same trait exist and may disagree).
5. Follow `next` or call `polygenic_scores(score_id=…)` for details and
   `polygenic_scores(trait=…)` to inspect every score. Promote a score only when
   `selection_eligible` is true. `polygenic_scores(best_per_trait=True)` picks
   one eligible score per trait. If scores disagree, explain the difference and
   report the panel mismatch when present.
6. If the lens returns nothing, distinguish withheld ranks (`rank_withheld_reason`),
   blocked selection (`selection_excluded_reason` and `ranked_excluded` on raw
   score results), eligible comparisons with no tail and results filtered by grade.
   Changing `min_evidence` can show lower grades among already eligible results.
7. For one named trait ("where do I stand on height?"), use
   `polygenic_scores(trait='height')` directly. For a category, pass only `topics` listed
   by the `genome://prs/topics` resource, or by
   `list_vocabulary(kind='prs_topics', contains='heart')` when your client cannot read
   resources; unknown topics are rejected with the valid list.

For example, a synthetic score with 19 of 20 published sites supported can retain
a raw percentile of 100. If possible dosages at the remaining site move the
score to the middle of the panel, explain the unstable comparison and keep the
score out of the report's headline. Retain the raw rank's range warning.

## Ancestry story

1. `infer_ancestry()`. It returns the most likely superpopulation (AFR, AMR, EAS, EUR,
   SAS), `confidence`, `runner_up` and all five `posteriors`. It is approximate and
   superpopulation-level: markers are correlated, so confidence is overstated, and real
   people are admixed. Present it as a hint ("your genome looks most like the European
   reference samples"), never as an identity, and defer to what the person knows of
   their family.
2. `discover(lens='fun', population=…)` and pick the traits that carry a migration story:
   lactase persistence (dairying spread a persistence variant through Europe), skin
   pigmentation (SLC24A5, SLC45A2: lighter skin at high latitudes), eye colour (HERC2),
   hair thickness (EDAR: East Asian and Native American history), alcohol flush (ALDH2:
   East Asian). Tell them as "your genome carries a chapter of this story", using the
   `rarity` phrase to show how common their version is.
3. Keep pigmentation strictly descriptive: these variants trace where ancestors lived and
   how much sun they had, and nothing else.
4. For haplogroups, archaic alleles and the closest reference groups, go to the deep
   ancestry recipe below. The server still computes no regional ancestry percentages and
   no relatives; if asked for those, say so plainly.

## Deep ancestry

For "what's my haplogroup?", "do I have Neanderthal DNA?", "where exactly are my
ancestors from?".

1. `infer_ancestry()` first, for the superpopulation. Then `lineage()`.
2. Read each of the four sections' `available` flag and, when it is false, its `reason`
   aloud. A section that could not be computed is not an absence of ancestry.
3. `maternal` and `paternal`: give the haplogroup and its confidence, and say plainly
   that each describes one line of descent, not the person's ancestry as a whole. Keep
   the paternal wording the tool gives, including "or one of its sub-branches"; there is
   no paternal section when the data holds no Y, and the section words nothing about
   anyone's sex.
4. `archaic`: tell one or two of the items with their own sentences and frequencies.
   These are specific verified alleles, not a percentage of archaic ancestry: never add
   them up into "x% Neanderthal".
5. `finer_ancestry`: read `statements` as given, all of them, including the sentence
   about the regions the 1000 Genomes reference set does not cover. Do not reword them.
   A `status` of `between_or_outside_reference` or `not_placed` means the rule declined
   to name a group, which is an answer, not a failure.
6. Use `population` and `population_source` to say which ancestry the archaic
   frequencies were read against; pass `lineage(population='EAS')` to change it.

## The clinical check

For "do I have any disease-causing variants?", "am I a carrier of anything?", "what
about ACMG findings?", and for any question about cancer or disease risk. Read
`SKILL.md` section 5 first.

1. `clinical_variants()` with its defaults, which return findings in every gene. Report
   `cannot_see`: what this method cannot detect.
2. Open the report with what a clinically classified finding means: carrier status,
   and that most people carry few or none.
3. Per finding: gene, condition, `interpretation_text` as returned, zygosity, the
   ClinVar stars with `review_status_plain`, and the caveat that matters most. The
   `grade`/`basis` are `claim-level:` from ClinVar's review status, not a paper-type
   proxy. Use `query_variant(rsid=…)` for call quality, or `query_variant(chrom=…,
   pos=…)` when the finding has no rsID, and `search_literature(pmid=…)` for a cited
   paper.
4. `held_back` names what the star bar withheld and the call that shows it. Offer the
   `min_stars` call if they want single-submitter records. If the person would rather not
   see BRCA1/2 or the neurodegeneration genes, use `clinical_variants(include_sensitive=False)` from
   then on; `held_back.sensitive_genes` then counts what it withheld, on an unfiltered
   query only.
5. Distinguish the observed call from ClinVar's classification. "Nothing found" means
   not detected by this method. Cite sources for any screening, prevention or
   treatment options to discuss with a qualified clinician.

## Pharmacy preparation

For "do my genes affect my medicines?" and any request for a medicines report.

1. `pharmacogenomics()`, then `pharmacogenomics(gene='CYP2C19')` or whichever gene they
   name, for every site of one gene.
2. Report resolved genotype rows as `sites_measured`. Explain `sites_supplied_reference`
   as inferred reference from regional evidence. Its subcounts are
   `sites_supplied_explicit`, `sites_supplied_depth` and `sites_supplied_unknown`.
   Report `sites_assumed` with `sites_estimated` as a subset and
   `sites_undetermined` with `sites_not_covered` and `sites_filtered` as subsets.
   Read the per-site `origin` and call. Coverage depth describes the region.
3. Give the reported `phenotype` with its `confidence`. The tool evaluates all
   consistent pairs and shows up to 20 diplotypes and up to 20 names per candidate
   group, with totals. A shared known phenotype or a unique best with known
   phenotype can supply the call. Disagreeing ties, an unknown winner or an unread
   site that blocks a normal call can leave it unresolved. Use `ambiguity` and
   `phenotype_candidates` to explain why and keep alternatives. Read the `notes`.
   For a truncated gene list, use the named calls in `truncation`.
4. `not_callable` and its reasons, so the person knows what the panel does not cover
   (CYP2D6, G6PD, HLA-A, HLA-B and others).
5. Drug pairs: the drug, CPIC's level, the guideline link and the `recommendation` as
   returned (CPIC's own text for their phenotype, dosing guidance included), with the
   `implication`. `classification` is the strength of that recommendation.
6. Keep alternatives conditional on phenotype and population. Say when guidance is
   missing. Separate CPIC's published guidance from personal instructions.
   Never tell someone to start, stop or change medication. Recommend confirming
   medication decisions with a qualified clinician and appropriate testing.

For example, if the panel leaves two phenotypes unresolved and a user asks whether
to change medication, open with “This result cannot establish which guidance applies
to you. Two phenotypes fit the calls. Confirm the result and any medication change
with a qualified clinician.” Then explain the alternatives with their sources.

In the synthetic TPMT control, 45 supplied callable sites with no genotype rows
give 0 measured and 45 supplied-reference sites. Inference alone supports at most
moderate confidence and no prescribing insight. An otherwise qualifying
highlights card is at most grade B with actionability `none`.

## One trait from claim to evidence

For a curious person who wants to see how a genetic claim is built.

1. `discover(lens='fun')` and pick one trait together. Tell its `outcome` and curated
   grade; the `claim-level:` basis means somebody judged the claim itself.
2. `query_variant(rsid=…)` for the raw call: `gt` with `ref`/`alt`, plus `dp`/`gq` if
   the call is weak. `no_coverage` means insufficient coverage to call. The site
   may be shallowly covered or not read at all. The genotype is unknown. Do not
   exclude the variant or infer exact depth from status alone.
3. `query_findings(rsid=…)` for SNPedia's page as plain-text `content` and the `pmids`
   it cites. That page's grade is a different kind, a `paper-type proxy:` basis, so say
   "judging by the kind of studies cited". Some panel traits have no SNPedia page; say
   so rather than inventing one.
4. `search_literature(pmid=…)` for one of those papers, described by its
   `evidence_label`. The mirror is a subset of PubMed, so a PMID it does not hold is
   not a missing paper.
5. Close with the trait's `self_check` question.

## Deep dive on a topic the user names

For "anything about my heart?", "what about sleep?", "tell me about caffeine".

1. Translate the topic to clinical vocabulary first ("heart attack" to "myocardial
   infarction", "high blood pressure" to "hypertension"). The `genome://mesh` resource
   lists the descriptors the collection uses, and
   `list_vocabulary(kind='mesh', contains='sleep')` does the same when resources are
   unavailable.
2. `query_findings(keyword=['term one', 'term two'], population=…, clump=True)`. List
   items are OR'd; words within an item are AND'd. You get SNPedia findings whose text
   matches plus `pmid` findings: papers cited by variants the person carries. `clump=True`
   collapses correlated findings to one lead. This is the slowest tool on the server
   (about 6 seconds), so call it once with the right terms rather than probing.
3. `search_literature(query=…, order_by='evidence')` for the strongest papers first;
   describe each by its `evidence_label`. This keyword search covers only papers whose
   full text is cached locally, so step 2 often finds more.
4. If relevant, `polygenic_scores(trait=…)` for a published score on the topic.
5. If any search returns nothing, read its `suggestion`, reformulate once and retry. If
   it still finds nothing, say that this local collection has nothing on it, which is not
   the same as nothing being known.
6. Health topics: tell them plainly, with absolute risk where possible and what can be
   done about it. For cancer or other
   disease risk, add `clinical_variants()` (the clinical check recipe) to the report.

## Briefing on one variant

For "what is rs…?" or "do I have the … variant?".

1. `query_variant(rsid='rs…')` (or `chrom` and `pos`; pass `build='GRCh38'` if the
   coordinates are GRCh38). Read the outcome:
   - variants returned: verify the position and alleles before attributing a call
     to an rsID. Report the genotype (`gt` with `ref`/`alt`) and call quality
     (`dp`, `gq`). Leave ambiguous matches unresolved.
   - `status='homozygous_reference'`: explain the coverage evidence for a reference
     call and how it was inferred.
   - `no_coverage` means insufficient coverage to call. The site may be shallowly
     covered or not read at all. The genotype is unknown. Do not exclude the variant
     or infer exact depth from status alone.
   - `filtered` or `estimated_coverage`: the genotype is unknown.
   - `deleted`: a deletion that starts earlier covers the site. Follow `next` for its
     genotype before you describe the site.
   - `not_found` or insufficient evidence: explain the returned reason. A missing
     row alone cannot establish reference status or exclude the variant.
2. `query_findings(rsid='rs…', population=…)` for SNPedia's interpretation: `summary`,
   plain-text `content`, `magnitude`, `repute`, `rarity_phrase`, `frequency_flag`, and the
   `pmids` the page cites. A bare rsID query is exempt from the response cap, so the
   whole page comes back. `query_findings(gene='…')` does the same for a whole gene.
3. `search_literature(pmid='…')` for the most relevant cited paper, often offered in
   `next`.
4. Tell it with the five beats.
