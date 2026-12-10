# genoscope tour recipes

Each recipe is a short sequence of calls and what to do with the output. They assume
the storytelling pattern, evidence wording and sensitive-topic rules in `SKILL.md`.
Adapt freely: if the user steers, follow them, and use the `next` calls results offer.

## First-time tour

For "what's interesting about my genome", "surprise me", or a first conversation.

1. `genome_summary()`. Pick one or two orienting facts: how many variants were called,
   whether call quality looks good (`call_quality.mean_dp`, `mean_gq`), the ancestry
   hint in `annotation.ancestry`. Skip the rest unless asked. If `notes` says a source
   is missing (no polygenic scores, no literature), adjust the plan quietly.
2. `discover(lens='fun', limit=3)`. Open with something checkable and harmless; play it
   as a mini guessing game (see below) or simply tell two of them.
3. `discover()` (lens `surprising`). Before telling each item, look at `direction` and
   the title. Tell the rare, neutral or good ones with the five beats. If one concerns a
   serious condition, do not tell it here; later, mention that there is a health-related
   finding and ask whether they want it.
4. Offer the next steps in one line: good news, where they stand on polygenic scores,
   their ancestry story, or more traits. Let them choose.

## Fun-traits guessing game

The panel holds 18 curated, replicated traits (lactose tolerance, earwax type, bitter
taste, eye colour, violet scent, alcohol flush, freckles, norovirus resistance, hair
thickness, asparagus smell and others), graded A or B at claim level.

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
   - **An assumed reference.** With caveat `assumed_reference_no_coverage_track`, the
     genome simply has no variant at that site; on whole-genome data that most likely
     means the reference genotype, but it was not measured directly.
   - **Other variants not tested.** The panel reads one SNP per trait. Several caveats
     name other variants or genes that also matter (other lactase-persistence variants in
     East African and Middle Eastern populations, MC1R for freckles, a second FUT2 variant
     in East Asians).
   - **Ancestry fit.** `outside_established_ancestry` means the trait was established in
     other populations, so the prediction is weaker here.
   - **A low-confidence call** (`low_confidence_call`): the genotype itself may be wrong.
5. Keep score lightly if the person enjoys it. For the next round call
   `discover(lens='fun', limit=5, offset=5)`, and so on until `total_matches` is reached.
   If `notes` says some traits could not be determined, say so once ("two traits could
   not be read from your data") rather than skipping silently.
6. A curious person may want the raw call: the insight's `next` offers
   `query_variant(chrom=…, pos=…)` for a real call and `search_literature(pmid=…)` for a
   cited paper in the local collection. An assumed reference has no `query_variant` entry,
   because there is no row to show.

## Good news

1. `discover(lens='good_news')`. These are genotypes and genotype combinations (genosets)
   that SNPedia's editors rate Good, with magnitude 1 or more.
2. Tell three to five with the five beats. Add "judging by the kind of studies cited" to
   the evidence phrase: the grade is a paper-type proxy. "Good" is an editor's rating, so
   say "rated favourable" rather than "protective" unless the content says protective.
3. If an item has `clump_size` > 1, it stands for several correlated findings at one
   locus; tell it once.
4. Drill into one the person likes with its `next` (`query_findings(rsid=…)` for the
   SNPedia text, `search_literature(pmid=…)` for the best cited paper).

## Where I stand (polygenic)

1. `discover(lens='polygenic_extremes')`. Start with `base_rate.statement` in your own
   words: of the traits scored, some sit in the top or bottom 5% by chance alone, and
   about `base_rate.expected_in_tails` would be expected for anyone. Being extreme on a
   few traits is normal.
2. Then tell two or three extremes. The `rarity` phrase gives the standing ("higher than
   about 97% of EUR reference individuals"); call it a rank against a reference panel,
   not a diagnosis or a measurement of the trait. For a disease score, a high percentile
   raises relative risk modestly; it does not mean the person has or will get the
   condition.
3. Caveats to watch: `outside_reference_range` (beyond every reference individual, which
   can be a scoring artifact), `reference_population_mismatch` (the reference panel is not
   their ancestry), `low_coverage`, `n_other_scores_for_this_trait=K` (other published
   scores for the same trait exist and may disagree).
4. Follow `next`: `polygenic_scores(score_id=…)` for the score's details,
   `polygenic_scores(trait=…)` to see every score for that trait. If several scores
   disagree, say so; that disagreement is itself the honest answer.
5. If the lens returns nothing and `notes` mentions a reference population mismatch, the
   person's ancestry has no reference panel for these scores. Explain that, and only then
   offer `discover(lens='polygenic_extremes', min_evidence='C')` with the caveat attached.
6. For one named trait ("where do I stand on height?"), use
   `polygenic_scores(trait='height')` directly. For a category, pass only `topics` listed
   by the `genome://prs/topics` resource; unknown topics are rejected.

## Ancestry story

1. `infer_ancestry()`. It returns the most likely superpopulation (AFR, AMR, EAS, EUR,
   SAS), `confidence`, `runner_up` and all five `posteriors`. It is approximate and
   superpopulation-level: markers are correlated, so confidence is overstated, and real
   people are admixed. Present it as a hint ("your genome looks most like the European
   reference samples"), never as an identity, and defer to what the person knows of
   their family.
2. `discover(lens='fun', population=…)` and pick the traits that carry a migration story:
   lactose tolerance (dairying spread a persistence variant through Europe), skin
   pigmentation (SLC24A5, SLC45A2: lighter skin at high latitudes), eye colour (HERC2),
   hair thickness (EDAR: East Asian and Native American history), alcohol flush (ALDH2:
   East Asian). Tell them as "your genome carries a chapter of this story", using the
   `rarity` phrase to show how common their version is.
3. Keep pigmentation strictly descriptive: these variants trace where ancestors lived and
   how much sun they had, and nothing else.
4. The server does not compute haplogroups, regional ancestry percentages or relatives;
   if asked, say so plainly.

## Deep dive on a topic the user names

For "anything about my heart?", "what about sleep?", "tell me about caffeine".

1. Translate the topic to clinical vocabulary first ("heart attack" to "myocardial
   infarction", "high blood pressure" to "hypertension"). The `genome://mesh` resource
   lists the descriptors the collection uses.
2. `query_findings(keyword=['term one', 'term two'], population=…, clump=True)`. List
   items are OR'd; words within an item are AND'd. You get SNPedia findings whose text
   matches plus `pmid` findings: papers cited by variants the person carries. `clump=True`
   collapses correlated findings to one lead.
3. `search_literature(query=…, order_by='evidence')` for the strongest papers first;
   describe each by its `evidence_label`. This keyword search covers only papers whose
   full text is cached locally, so step 2 often finds more.
4. If relevant, `polygenic_scores(trait=…)` for a published score on the topic.
5. If any search returns nothing, read its `suggestion`, reformulate once and retry. If
   it still finds nothing, say that this local collection has nothing on it, which is not
   the same as nothing being known.
6. Health topics: the person asked, so tell them, but with the calm framing from
   `SKILL.md` section 7, absolute risk where possible, and a pointer to a clinician for
   anything serious.

## Briefing on one variant

For "what is rs…?" or "do I have the … variant?".

1. `query_variant(rsid='rs…')` (or `chrom` and `pos`; pass `build='GRCh38'` if the
   coordinates are GRCh38). Read the outcome:
   - variants returned: report the genotype (`gt` with `ref`/`alt`), and call quality
     (`dp`, `gq`) if it is low;
   - `status='homozygous_reference'`: sequenced and matches the reference, so they do not
     carry the alternative allele;
   - `status='no_coverage'`: the site was not reliably read; the answer is unknown;
   - a `not_found` error: no variant row and no coverage track, so reference and
     unsequenced cannot be told apart. On whole-genome data reference is most likely,
     but say it was not measured.
2. `query_findings(rsid='rs…', population=…)` for SNPedia's interpretation: `summary`,
   plain-text `content`, `magnitude`, `repute`, `rarity_phrase`, `frequency_flag`, and the
   `pmids` the page cites. `query_findings(gene='…')` does the same for a whole gene.
3. `search_literature(pmid='…')` for the most relevant cited paper, often offered in
   `next`.
4. Tell it with the five beats; if it is a health variant, use the sensitive-topic rules.
