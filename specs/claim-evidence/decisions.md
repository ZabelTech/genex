# Decisions: claim-evidence (binding; settled by the orchestrator, owner may veto)

The owner asked for this batch to run without check-ins. Reviewers should raise only
escalations that change what the owner gets; the orchestrator settles them here.

- **D1 (J1). Replication rule R2.** A pair (rsID, mapped EFO trait) is replicated when
  at least two distinct publications report it at p < 5e-8 and at least one of them does
  not list UK Biobank as a cohort. Single-rsID rows only; use `PVALUE_MLOG`. Expected
  about 38,794 pairs over 25,946 rsIDs (research §3); the build prints its counts.
- **D2 (J2, J3). A GWAS hit is a separate statement, grade B, always.** It never changes
  the grade or the wording of the SNPedia claim it sits beside. No grade A from GWAS.
- **D3. `discover` never shows ClinVar-derived content**, under any lens or parameter,
  and takes no `include_clinical` parameter. It does not consult `clinvar.db` at all (so
  nothing about a pathogenic record, including in the gated genes, can leak through a
  grade, a `sensitivity` value or a count). The `actionable` lens always carries one
  fixed `next` entry, `clinical_variants()`, whether or not that tool would find
  anything. This is stricter than plan decision 4 and replaces the ClinVar rows of
  research §6–§8 for `discover`.
- **D4. `clinical_variants` findings carry `grade`**: A for 3–4 stars, B for 2 stars,
  C for 1 star, with `basis` starting `claim-level: ClinVar review status …`. A
  low-penetrance or risk-allele record is capped at B. This is a field added to that
  tool's finding model; its gates and wording are untouched.
- **D5 (J4). No new evidence-level field**: the first word of `basis` carries it, one
  fixed, tested prefix per source. `claim-level:` for curated panel entries,
  CPIC-derived pharmacogenomics insights and GWAS statements; `paper-type proxy:` for
  SNPedia and genoset insights; `score-level:` for polygenic insights (the grade is
  about the score's published validation, not about a variant claim).
- **D6 (J5). Lifestyle list in code**: panel ids `lactase_persistence`,
  `alcohol_flush_aldh2`, `alcohol_flush_adh1b` are `lifestyle`; no new panel key.
- **D7. `sensitivity` without ClinVar.** `serious` when the gene is on the ACMG list
  (`mcp_server/acmg_sf.json`) or in the fixed list of research §7, when the rsID is
  rs429358, or when a keyword of research §7 matches the title, summary or trait.
  Curated panel and lineage items are `light` (checked after the gene and rsID rules,
  before the keyword rule, so a pigmentation trait is not made `serious` by a
  "carcinoma" GWAS trait). Everything else is `health`. A polygenic score for a keyword
  condition is `serious`.
- **D8 (J6). `highlights` default size 8**; other lenses keep 5.
- **D9. `highlights` leaves `serious` items out and says how many**, with a `next`
  pointing to `discover(lens='risks')`. Source order: fun, surprising, pharmacogenomics,
  good_news, polygenic_extremes. Paging slices the interleaved list.
- **D10 (J7). `genome_summary` offers `discover()` whenever any `highlights` source
  works.**
- **D11 (J8). Mirror holds replicated pairs only.**
- **D12 (J9). Serious gene list = ACMG list + the fixed list of research §7.**
- **D13. The default lens changes to `highlights`.** The fun-traits spec line saying fun
  is never blended and the default stays `surprising` is superseded (the plan is newer);
  add one line to that implemented spec noting it.
- **D14. A pharmacogenomics insight never tells anyone to change a medicine.** Its
  sentence names the gene, the phenotype and that CPIC has prescribing guidance for the
  listed drugs, and says to raise it with a prescriber or pharmacist before or when one
  of them is prescribed. Ambiguous or withheld phenotypes produce no insight.
- **D15. A serious keyword in an attached GWAS statement's trait does make the insight
  `serious`**, exactly as one in the title or the SNPedia summary does; D7's "title,
  summary or trait" covers the trait of any statement attached to the insight. The
  default `highlights` deck is meant to be light, and a panel item is checked against
  the panel's own classification before the keyword rule, so a pigmentation variant
  whose GWAS trait mentions a carcinoma is held back rather than printed under a light
  heading. Two consequences must be visible rather than silent: the held-back count is
  reported (D9), and the spec must state that an insight's sensitivity can therefore
  change when the GWAS mirror is built, because the trait text only exists then.
- **D16. `lens='actionable'` shows `serious` items, each carrying its `sensitivity`.**
  D9 scopes the hold-back to the default deck; a caller that asks for actionable items
  by name has asked for exactly these, and hiding an item meant for a conversation with
  a clinician defeats the lens. The fixed `clinical_variants()` pointer stays.
- **D17. VKORC1 and CYP4F2 produce no `discover` insight**, because the bundle gives
  them no CPIC phenotype and D14 forbids an insight whose sentence cannot name one.
  Inventing a genotype-titled sentence for them would need new medicine wording and a
  second inclusion path, which is beyond this stream. Two things make the gap honest
  rather than hidden: the `discover` docstring says which pharmacogenes it can and
  cannot speak for, and when `pharmacogenomics` insights are in play the response
  carries a note that two genes with CPIC guidance, one of them VKORC1 for warfarin,
  are reachable only through `pharmacogenomics(gene=...)`. That note names no result.
- **D18 (spec escalation). The replication rule reads UK Biobank per pair**, as the spec
  has it: a publication counts as the non-UK-Biobank support for a variant-trait pair
  unless that pair's own rows come from a UK Biobank study. This matches the research's
  own `ukb_only` definition, and the alternative (a publication with any UK Biobank study
  anywhere in the catalog never counting) would discard replications the paper genuinely
  provides from other cohorts. The research's count of 38,794 replicated pairs may have
  been measured under the stricter reading and the measuring script is gone, so the build
  prints its own count, warns when it differs from 38,794 by more than 5%, and the final
  summary records both numbers. A difference is then visible rather than quietly
  absorbed; it is not by itself a reason to change the rule.
- **D19. The plan names the interpreter that actually works here.** There is no `python`
  on PATH on this machine and the system `python3` has neither `pydantic` nor `mcp`
  installed; every test command in the spec and plan must use
  `/tmp/claude-1000/s/470482332199/scratchpad/new/bin/python`, with
  `GENOSCOPE_USAGE_LOG=off` for the unittest run and `GENOSCOPE_REQUIRE_AUTH=0` for
  `tests/test_upload.py`, each under `timeout`. Any verification step that needs a real
  genome, SNPedia, PRS or ClinVar database cannot run in this worktree (`data/` is absent
  and gitignored): such steps are written as hermetic-fixture steps, and anything that
  genuinely needs real data is handed to the orchestrator as a deploy-time check instead
  of being pretended to in the plan.
- **D20. New test fixtures set every environment variable the new code reads.** The
  existing `_ENV_KEYS` in `tests/test_discover.py` covers four databases; the GWAS mirror
  adds another path, so the fixture helper is extended rather than left to leak the
  developer's own environment into a test run.

## Review round (settled by the orchestrator after the independent diff review)

- **D21. The serious hold-back must match on what conditions are actually called.**
  Whole-word keyword matching lets compounds through, so "lung adenocarcinoma",
  "cholangiocarcinoma", "glioma", "glioblastoma", "multiple myeloma", "neuroblastoma",
  "osteosarcoma", "meningioma", "mesothelioma", "malignant neoplasm", "motor neuron
  disease", "Lewy body disease", "sudden infant death syndrome", "suicidal ideation",
  "heart failure", "stroke" and "cystic fibrosis" all read as light, and a deck built
  from real polygenic scores showed two cancers while holding back only the third. Match
  on stems or substrings so a compound containing a serious term is serious, keep an
  explicit exception list for the measured false positives ("tumour/tumor necrosis
  factor levels", "anti-tumour/anti-tumor necrosis factor response"), and pin the whole
  keyword and exception lists in a test against the spec so neither can drift silently.
- **D22. A carrier finding for a severe recessive condition is serious.** The reviewer
  found `CFTR: Cystic fibrosis carrier` and `HBB: Sickle cell trait carrier; 1 in 4
  children affected if partner is a carrier` in the default deck at slots 5 and 2, with
  no held-back note. Carrier status for a severe condition is reproductive information
  with real consequences; it belongs behind the same hold-back as the condition itself,
  reachable by lens and counted.
- **D23. The pharmacogenomics insight fires on the phenotype whose guidance differs from
  standard care, not on "not normal".** The current rule inverts CYP3A5: a genome with
  no call at rs776746 is read as `*3/*3`, labelled Poor Metabolizer, and shown as a
  grade-A "discuss with a clinician" card built entirely from assumed-reference sites,
  while the genome CPIC's tacrolimus guidance is actually about -- the expresser -- gets
  no insight at all. Two changes, and the implementer verifies both against the bundled
  CPIC recommendation text rather than against the phenotype's name:
  (a) the insight fires when the bundle's own recommendation for that phenotype differs
  from the recommendation for the gene's population-typical phenotype; where that cannot
  be determined from the bundle, no insight is emitted and the gap is noted;
  (b) [Evidence policy v1](../plans/evidence-policy.md) applies the
  no-direct-support cap to every form of inference. Only resolved genotype
  rows count as measured. With zero measured sites the result can reach at
  most moderate confidence and grade B. Actionability is `none`. Reject
  missing, empty or inconsistent evidence. Keep direct positive controls and
  test the non-typical inferred case through both decks. See D35 for the
  comparator. Product and qualified domain review remains open.
- **D24. Per-drug CPIC levels are not flattened to the best one.** "CPIC has prescribing
  guidance (level A) for amitriptyline, brivaracetam, citalopram ... and 10 more" is
  false for the level-B drugs in that list, and the basis line repeats it. State the
  level per drug, or name the count at each level; never apply the best level to all.
  The spec's template is amended accordingly.
- **D25. A pharmacogene that cannot be called says so (Rule 11).** An upload where all
  eleven genes are undetermined currently returns "no candidates", which reads as
  "nothing to discuss". Emit the same kind of note the fun panel already emits, naming
  how many genes could not be determined and why, and do not let a withheld phenotype
  disappear without a note. The hand-typed "two pharmacogenes" in the gap note is
  replaced by the real count from `pgx.NOT_CALLABLE`.
- **D26. The medicine-wording check covers every path to the user, not only the CPIC
  template.** A SNPedia summary reading "Reduce warfarin dose; stop if bleeding" is
  printed verbatim today, in the same response that says VKORC1 is not covered. Run the
  forbidden-wording check over every rendered insight string whatever its source; an
  insight that fails it is withheld with a note, never silently reworded. D14 is about
  what the user reads, not about which template produced it.
- **D27. An unreadable catalog degrades to a note, never to an opaque error.** A
  zero-byte or corrupt `prs.db` makes the default `discover()` raise a `ToolError`
  because only `GenoscopeError` is caught. Catch what SQLite actually raises, as the
  GWAS and pharmacogenomics sources already do, and emit the source-unavailable note.
- **D28. The GWAS build does not claim a replication it has not shown.** Treat as
  defects: the UK Biobank check matching only the exact tokens `UKB` and `UKBB`, so
  `UK Biobank`, `UKBiobank`, `UK_Biobank`, `UKB-PPP`, `UKB;FinnGen` and the rest count as
  independent cohorts; an empty `PUBMEDID` counting as a publication; and an infinite
  `PVALUE_MLOG` being accepted. Match cohort labels case- and separator-insensitively on
  a documented list, reject rows with no publication id, and reject non-finite
  significance values. For composite mapped traits ("body mass index, waist-hip ratio"),
  state in the spec which reading the builder uses and why, and make the statement's
  wording true under that reading.
- **D29. The deck's own tests must exercise its real sources.** 44 non-equivalent
  mutations survive all 1,108 tests, and the cause is structural: the deck tests stub
  `_deck_run`, and the rest run at `min_evidence='D'`, so nothing checks what the deck
  passes to its sources. A deck that ignores `min_evidence` entirely passes the suite
  today -- and does show grade C and D items at the default bar. Add tests that drive
  the real sources through the deck at the default bar, covering at least: the bar
  reaching every source, the hold-back for each source, population reaching each source
  and the response, source order, the withheld sum, the `genome_summary` hooks, and the
  `next` entries. Then re-run the reviewer's surviving mutations and report which now
  fail; any that still pass are listed with a reason.
- **D30. The remaining smaller findings are fixed as named**: the low-penetrance clause
  appended when no cap applied; the withheld count summed per source so it
  double-counts; the duplicated degrade note; the missing fallback-panel note when
  ancestry cannot be inferred; `base_rate` surviving after the last polygenic insight is
  shed; gene caveats saying "see the ABCG2 result in this response" where it is not;
  `_withheld_note` hard-coding `min_evidence='C'` whatever the bar; the hand-typed
  `data/gwas.db` in the absent-mirror note when `GWAS_DB` overrides it; and
  `gene_symbol` keeping only the first GENEINFO symbol, which can hide a serious gene
  listed second.
- **D31. Two findings are accepted as they are, with their reasons recorded.** The DPYD
  compound-heterozygote result rests on an unphased trans assumption and already carries
  that caveat, which is the honest treatment. The GWAS statement limit of three per
  insight (D15) can leave a serious trait unattached when an rsID has more replicated
  traits; raising the limit would cost response budget for a rare case, so it stays, and
  the spec records the consequence.

## Review round 2 (settled by the orchestrator after the mutation re-run)

- **D32. The medicine-advice filter must catch advice that names no dose.** Measured on
  the fixed code, every one of these is shown rather than withheld: "Avoid codeine",
  "Stop taking simvastatin", "Do not take clopidogrel; use an alternative antiplatelet",
  "Reduce warfarin by half", "higher dose of warfarin needed", "Half the usual dose is
  recommended", "may require a higher dose". The filter requires a dose word near an
  advice verb, so the plainest and most dangerous form -- an imperative naming a drug --
  passes. Fix the rule, not the examples: an advice verb beside a **medicine name** is
  advice whether or not a dose is mentioned, and a dose phrase is advice whether or not
  it names a drug. The medicine list comes from the shipped CPIC bundle's own drug names
  (it has them), not from a hand-typed list, so it cannot drift from the data; where a
  string names no known drug and no dose, it passes as before. Pin the verb list, the
  dose-phrase list and the derivation of the medicine list in tests, the way the serious
  keywords are pinned (`_ADVICE_VERB` and `_DOSE_WORD` are currently unpinned, which is
  why three mutations against them survive). Re-run the reviewer's seven strings as test
  cases, and check that no shipped panel or CPIC string trips the stricter filter.
- **D33. The substring match needs its false positives measured, not guessed.** Moving
  from whole-word to substring matching fixed the compounds and introduced new errors:
  "stroke volume" (a real cardiac GWAS trait), "heat stroke", "bipolar cell", "lethal
  dose" and "prion protein levels" now read as serious, so light findings are hidden.
  Extend the exception list with these and any others found by running the matcher over
  every trait string available offline -- the shipped panel, the pgx bundle, the test
  fixtures and the EFO labels in `specs/claim-evidence/research.md` -- and report the
  full list of matches so the exceptions rest on a measurement. The real GWAS and
  SNPedia vocabularies cannot be checked here; that goes on the deploy list.
- **D34. The medicine filter runs before paging, not after.** Withholding after the page
  is cut leaves a short page while `total_matches` still counts the withheld item. Filter,
  then page, then count.
- **D35. The comparator is documented as what it is.** `_pgx_typical_phenotype` is not
  the population-typical phenotype: it is the phenotype of the modal allele paired with
  itself, which is a different thing (for UGT1A1 in Europeans that homozygote is about
  13% of people). It gives the right answer for every shipped gene because that
  homozygote is CPIC's default comparator throughout, which is a fact about the bundle
  rather than a property of the method. Rename it and rewrite its docstring to say so,
  and record the DPYD fragility the reviewer found: the bundle carries no frequency for
  the DPYD reference allele, so the vote falls to two normal-function alleles and happens
  to be right. The pinning test that would catch a bundle refresh changing this stays.
- **D36. The D3 gate test closes the direct-connection route.** `NoClinvarTests` guards
  `config.connect_ro("clinvar")` only, so a mutation that opens the ClinVar file directly
  with `sqlite3.connect(config.clinvar_db_path())` and prints a record count passes the
  whole suite. The code does not do this, but D3 is the strictest decision in the stream
  and its test should fail on any route to that file: assert on the path as well as the
  helper, for every lens.
- **D37. The deck fixtures must contain the cases the deck is judged on.** Three
  mutations survive only because the real-source fixture world never produces a
  pharmacogenomics card in `highlights`, so that slot, its evidence bar and its share of
  the withheld count are unobservable; the deck-order test reads `Insight.source`, where
  two different lenses share the value `snpedia`, so swapping them changes nothing it can
  see; and nothing exercises the ancestry-gate population. Give the fixture world a
  pharmacogene card, make the order test distinguish lenses rather than sources, and
  exercise the gate population.
- **D38. `_SERIOUS_GENES` is pinned like the keyword lists**, and a fixture row exists
  that is serious by gene alone and one that is serious by `rs429358` alone, so removing
  a gene or dropping the gene or rsID argument fails a test.
- **D39. The GWAS fixtures cover the cases the rules describe**: a pair with ten or more
  publications (so the grade cannot be raised unnoticed), tied publication counts (so
  both tiebreaks are exercised), a statement asserted under lens `risks`, a pair with
  three or more PMIDs (so an off-by-one count fails), a PMID whose rows are non-UK
  Biobank then UK Biobank, a repeated study accession, a trailing-slash EFO id, and the
  build report's rsID count. `_is_ukb_cohort` also still misses `UKB_PPP`, `UKBB_EUR`,
  `UKB2`, `UK-BB`, `U.K. Biobank` and `the UK Biobank`: match those too, and keep
  refusing the separator-stripped match that would swallow "UK Blood Donors".
- **D40. The remaining small gaps are closed**: the `genome_summary` hook tested per
  source rather than only all-present and all-absent (and not by patching the very
  function under test); the truncation-note boundary at 25 items; the `actionable`
  withheld note on a short page; `next == []` asserted on the old lenses; `base_rate`
  dropped when the medicine filter removes the last polygenic item on a page; and the
  genoset `basis` prefix.

## Review round 3 (measured against the real SNPedia vocabulary on the deployment)

- **D41. The medicine filter must not withhold statements that report a risk, only ones
  that instruct.** Run against the real `snpedia.db` on the deployment, the stricter
  filter withheld four candidates, and two of them are plain risk statements that a user
  should see:
  - `rs1057910` -- "reduction in warfarin" -- **withhold is correct**.
  - `rs2279343` -- "Lower doses" -- **withhold is correct**.
  - `rs4363657` -- "increased myopathy risk for statin" -- **false positive**. This is
    the SLCO1B1 statin-myopathy association, one of the most useful pharmacogenomic
    facts there is, and the filter now hides it.
  - `rs16969968` -- "lower risk for cocaine" -- **false positive**. A risk statement, and
    "cocaine" reached the medicine list through the `-caine` morpheme.
  Fix the rule so it separates instruction from description: a string that states a risk,
  an association or a response ("risk", "risk of/for", "associated with", "response to",
  "levels of") and contains no instruction directed at the reader is not advice, whatever
  medicine or quantifier it names. An imperative ("avoid", "stop taking", "do not take",
  "reduce", "halve"), or a dose phrase that tells the reader what dose to use, still
  withholds. Add all four strings above as test cases with these verdicts, and re-measure
  on the deployment afterwards -- the offline corpus cannot show this class of error,
  which is why it survived three rounds.
  Also reconsider `-caine` and any other morpheme that matches a non-prescription
  substance: the medicine list exists to catch advice about a medicine, and a recreational
  drug named in a risk statement is not that.
- **D42. A withheld candidate is counted and explained, not silently dropped.** The four
  withholdings above appear only in the server log. The response says nothing about them
  beyond the aggregate note, so a user cannot tell that a finding at a site they asked
  about exists but was held back. Report the count in the response note (it already is)
  **and** make the single-lens path name the rsIDs it withheld, so a caller can ask about
  them directly through `query_findings`, which applies no such filter. Withholding to
  avoid giving advice is right; hiding the existence of the finding is not.
- **D43. A withheld finding is reachable by following `next`, not only by reading prose.**
  D42 made the single lens name the sites it withheld, but the pointer lives in note text
  and the lens's `next` stays empty, so a client that follows `next` mechanically -- which
  is the whole point of having it -- never reaches them. When a lens withholds at least
  one item, `next` carries `query_findings(rsid=...)` for the first withheld site, and
  D40's pin is amended to allow exactly that case and no other. The decks still do not
  name ids (naming them breaks the deck's note de-duplication, as D42 found), so the deck
  points at the lens and the lens points at the genotype.
- **D44. The genoset gap stays open, as a recorded limit.** `query_findings` has no
  parameter that names a genoset, so a lens that withholds only a genoset leaves `next`
  empty and its note points at a bare `query_findings()`, which does reach it. Closing it
  properly means a new parameter, which is a behaviour change this stream is not allowed
  to make and which the honest alternative -- a call that silently resolves `gs1` to
  `rs1` -- would be far worse than. It is a named follow-up, recorded in the spec, in
  `DEPLOY.md` and in the test that pins it.
- **D45. D43 is amended to what the code can actually honour.** Taken literally it asked
  for `query_findings(rsid=...)` for every withheld id, which would have been silently
  wrong: `_norm_rsid` is a permissive search, so `PGS000018` becomes `rs18` and `gs1`
  becomes `rs1` -- a confident response about an unrelated variant. The call is therefore
  chosen per id kind: `query_findings(rsid=...)` for an rsID,
  `polygenic_scores(score_id=...)` for a score, nothing for a genoset or a gene. The note
  and `next` are rendered from one string so prose and machine-readable pointer cannot
  name different calls.

## Owner decisions, post-merge

- **D46 (owner). Naming a dose does not by itself make a sentence advice.** The dose-word
  veto in `_reports_rather_than_instructs` is removed: a sentence that reports a risk, an
  association, a response or a level, and instructs the reader to do nothing, is shown
  even when it names a dose. "Higher doses are associated with increased myopathy risk"
  is a fact about a published association, and withholding it was the conservative half
  the spec flagged for exactly this revisit. The instruction clauses are untouched, so
  "reduction in warfarin dose" and "Lower doses" -- which carry no reporting idiom --
  must still be withheld; prove that on the measured strings rather than assume it.
- **D47 (owner). `query_findings` gets a parameter that names a genoset.** D44's gap is
  closed as a behaviour change rather than left as a limit: a lens that withholds a
  genoset can then offer a call that reaches it, so every withheld id kind has a pointer
  and D43 is complete. The permissive rsID normaliser must not be the route -- that is
  the silent-wrongness D45 exists to prevent.
- **D48 (owner). The medicine-advice filter is removed entirely.** It withheld SNPedia's
  own summary text from `discover` when the text read as advice about a medicine (D14).
  The owner's call, and the reasoning that decides it: **the same sentence has always
  been readable through `query_findings`, which has no such filter**, so the filter never
  prevented a person from reading anything -- it only made two tools disagree about the
  same source text, at the cost of five rounds of false positives, two of which withheld
  real findings from this genome (the SLCO1B1 statin-myopathy association and a nicotine
  variant). A redaction that the next call undoes is not a safeguard; it is a defect with
  a good intention. What protects the person is the standing limit on what the assistant
  may *say* -- never suggest starting, stopping or changing a medicine without a clinician
  or pharmacist -- which is steering text, stays, and is pinned by tests in two places.
  Published source text is reported as what it is: what SNPedia says about a variant.
  Removed with it: the withheld counts and notes, the D42 id list and the D43/D45
  pointer, which existed only to make a withheld item reachable. **Not removed:** the
  serious-condition hold-back on the fun decks, the two clinical opt-in gates, the
  `pharmacogenomics` CPIC framing and its own never-advise text, and every standing limit
  in the instructions, the prompts and the skill. `query_findings(genoset=...)` stays --
  it is a useful way to address a rule by id, independent of why it was added.
- **D49 (owner). The serious-condition hold-back is removed too.** D9's rule kept an
  insight classified `serious` off the default deck, counted it, and pointed at a lens
  where it could be seen. It is withdrawn for the reason D48 gives: the item was always
  one call away, so the rule decided the *order* a person met their own genome in, not
  what they could learn, and that ordering is a judgement about a particular person on a
  particular day which a keyword list cannot make. **The `sensitivity` label stays**, and
  with it the gene list, the APOE marker, the keyword list and its measured exceptions:
  they are now classification rather than suppression, which is what makes an assistant
  able to choose how to introduce a heavy finding. The decks no longer choose for it.
  Nothing else changes: the clinical opt-in gates, the `min_stars` and `min_evidence`
  defaults, the pharmacogenomics refusals and every standing limit in the model-facing
  text stand. With both filters gone those limits are the whole of what stands between
  published text and a reader, so they are held to a stricter standard than before, not
  a looser one (see the skill-pinning follow-up).

- **Superseded in part 2026-12-14 by owner decision (`specs/original-feel` O10).** Every
  disclaimer, referral and hedge this spec required in tool output is removed; the
  descriptions of data quality stay. `specs/original-feel/decisions.md` O10 lists what
  changed here.
