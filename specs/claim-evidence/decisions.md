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
