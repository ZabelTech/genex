# Decisions: clinical-variants (binding)

Taken by the orchestrator on the research's judgement calls (research.md §10).
The owner can veto any of them later; D7 in particular is a product choice.

- **D1 (J1). Default `min_stars=2`**, parameter range 1–4; 0-star records are never
  reported. Findings with 1 star are held back by default and **counted** in the
  response with the exact call that shows them — the same pattern `discover` uses
  for `min_evidence`. Reason: the product's promise is "proven in science";
  single-submitter claims are shown on request, not by default. Stars are printed on
  every finding.
  - **Superseded 2026-12-13 by owner decision: the default is `min_stars=1`.** Every
    review level a ClinVar record can carry is now shown, single-submitter records
    included, and nothing is held back by stars unless the caller raises the bar. The
    rest of D1 stands: the range is still 1–4, 0-star records are still never reported
    at any setting, stars are still printed on every finding, and a caller who raises
    the bar still gets the count and the call that shows what it held back. The same
    decision put `discover`'s `min_evidence` on its floor (`'D'`) and
    `polygenic_scores`'s `min_coverage` at `0.0`. Reason given: the person reads their
    own genome and judges the evidence themselves; the server should not decide which
    quality levels they may see.
- **D2 (J2). Significance terms that count:** Pathogenic, Likely_pathogenic,
  Pathogenic/Likely_pathogenic, and their `low_penetrance` forms and combinations
  (so HFE C282Y is not dropped), with a visible `low_penetrance` flag. Suffix terms
  such as `|risk_factor` / `|drug_response` do not decide inclusion but are shown.
  Pure risk alleles / `risk_factor` records are out.
- **D3 (J3). Records whose ALT is `.` (the reference genome carries the variant;
  982 records including F5 Leiden) are excluded in v1.** Every response carries one
  fixed note that such sites are not assessed and names factor V Leiden as the
  best-known example.
- **D4 (J4). Inheritance comes from GenCC** (CC0): disease-level through the MONDO
  id when available, else gene-level when all of the gene's GenCC entries at
  Moderate or stronger agree, else "not determined". For ACMG-list genes the
  bundled ACMG inheritance and reporting rule take precedence. No OMIM.
- **D5 (J5). "Carrier" is said only** when the matched condition is recessive and
  the gene has no dominant condition in GenCC at Moderate or stronger. Otherwise
  the finding lists the inheritance modes and does not use the word carrier alone.
  Two different heterozygous P/LP variants in one recessive gene are reported as
  "two variants, phase unknown: could be on the same or on different copies".
- **D6 (J6). The ACMG SF v3.3 list ships as `mcp_server/acmg_sf.json`** with a test
  that fails if it does not hold exactly 84 genes.
- **D7 (J7). Second gate for sensitive genes.** `include_sensitive=False` by
  default hides findings in: BRCA1, BRCA2 (precedent: the FDA-authorised opt-in
  report) and adult-onset neurodegeneration genes with no effective prevention:
  LRRK2, GBA1, PRNP, APP, PSEN1, PSEN2, MAPT, GRN, SNCA, SOD1, TARDBP, FUS. The
  response says how many findings were hidden and how to show them, without naming
  the genes or conditions. The list is a named constant with this rationale.
- **D8 (J8). The catalog stores only the records of D2** (about 369k rows).
- **D9 (J9, J10). Somatic-only records (ORIGIN) and oncogenicity / somatic-impact
  fields are excluded.** Records spanning several genes report all genes; the ACMG
  and inheritance logic applies per gene. The response's fixed "cannot see" note
  lists: copy-number and structural variants, repeat expansions (for example
  Huntington's), reference-is-variant sites (D3), regions that short reads call
  poorly (naming CFTR poly-T), and that absence of a finding is not a clean bill.
- **D10 (J11). No pinned release.** The build takes `--vcf <path>` or downloads the
  current `clinvar.vcf.gz`; it reads the release date from the VCF header, stores
  it, and every response shows it. No automatic updates.
- **D11. Common-variant sanity flag.** A P/LP record whose ClinVar-supplied
  population frequency is 1% or higher gets a caveat token (it is either a known
  low-penetrance allele or a doubtful classification). No dependency on stream S1.
- **D12. Sex chromosomes and chrM.** Zygosity is reported as called; a chrX finding
  in a genome whose sex check (from `genome_summary`'s stored stats or its fallback
  helper) is male is worded as hemizygous; chrM findings carry a heteroplasmy
  caveat. An undetermined sex check changes nothing.
- **D13. Escalations.** The owner asked for this batch to run without check-ins.
  Reviewers should raise only escalations that change what the owner gets; the
  orchestrator settles them here.
- **D14. A direct query for a sensitive gene does not leak the answer.** When
  `gene` names a gene in the sensitive list and `include_sensitive` is false, the
  tool returns no findings and **no count** for it: only a fixed note, identical
  whether or not a finding exists, that this gene is shown only with
  `include_sensitive=True`. (Settles the spec reviewer's escalation; this overrides
  the spec where it reports `held_back.sensitive_genes` for such a query.) With
  `acmg_only=True` the hidden count stays as specified.
- **D15. 0-star matches are never mentioned**, not even as a count.
- **D16. `acmg_only=True` keeps findings in ACMG-list genes whose reporting rule is
  not met**, labelled `acmg_rule_met=false`; rule-met findings sort first.
- **D17. D14's silent path applies whenever `gene` names a sensitive gene and
  `include_sensitive` is false, with or without `acmg_only`.** `acmg_only=True`
  without such a `gene` reports the hidden count as specified. (Settles the plan
  reviewer's escalation; the plan's reading A.)
- **D18. With the gate closed, hidden sensitive findings are counted only on the
  unfiltered query.** `held_back.sensitive_genes` (and any note or `next` call that
  depends on it) is produced only when `include_sensitive` is false **and** neither
  `gene` nor `acmg_only=True` is given. On any filtered query with the gate closed
  the response carries no count of hidden sensitive findings: one fixed sentence,
  byte-identical whether or not such a finding exists, says that findings in the
  sensitive genes are neither shown nor counted in a filtered query and names the
  call that shows them. Reason: `acmg_only=True` narrowed the count to BRCA1/BRCA2,
  and a `gene=` symbol that shares ClinVar records with a sensitive gene (for
  example `LOC126862571` with BRCA1) bypassed D14. This replaces the last sentence
  of D14 and the second sentence of D17.
- **D19. A hidden sensitive finding never changes a visible finding.** With the gate
  closed, findings hidden as sensitive are left out of partner detection: they add
  no `partner_not_shown` caveat and do not change the interpretation or the ACMG
  rule of a visible finding. (Findings held back by `min_stars` keep the specified
  behaviour; their count is public by D1.)
- **D20. Partners are paired only through a gene the tool has knowledge of.** Two
  findings are "in the same gene" only if they share a symbol that has a GenCC row
  or an ACMG entry; read-through, antisense and `LOC` symbols never pair findings.
- **D21. A recessive-condition variant in an ACMG dominant gene is not worded as
  dominant.** When the gene is on the ACMG list and the variant's own conditions
  have disease-level GenCC rows of which none is dominant or semidominant, those
  modes join the mode set (interpretation becomes "unclear", not "one copy is
  enough"), `acmg_rule_met` is null, and a fixed note says the ClinVar condition for
  this variant is recessive while the ACMG entry for the gene is for a dominant
  condition. Such a finding is not sorted as ACMG-reportable.
- **D22. `truncating_only` with no recorded consequence is null**, with a
  "consequence not recorded in ClinVar" note; never "this variant is not one".
- **D23. The inheritance list shows every mode that shaped the wording.** When
  gene-level GenCC modes decided the interpretation, they are listed (one entry per
  gene, marked as gene-level).
- **D24. "Condition not specified" is a caveat only when no condition is named.** A
  record that names at least one condition next to `not_provided` / `not_specified`
  does not get the caveat (it applied to a third of real records and drowned the
  others).
- **D25. Fixed safety texts are pinned by tests as literals** copied from the spec,
  not compared with the module's own constants.
- **D26. A condition name that names a sensitive gene is withheld, not the finding.**
  Six 1-star records and one 2-star record in the real catalog carry a condition name
  that names a sensitive gene while the record's own gene is something else (for
  example "BRCA2-related cancer predisposition" on LINC00373 / NALF1 / TMEM132E, and
  "Cerebral amyloid angiopathy, APP-related" on a legitimate 2-star SPG11 record), so
  a gate-closed response printed `BRCA2` and `APP` unasked. With the gate closed, any
  condition name containing a sensitive gene symbol as a whole word is replaced by one
  fixed phrase saying the condition name is withheld because it names a gene that
  needs the second opt-in; the finding itself stays visible with its other conditions,
  its gene and its interpretation. Hiding the whole finding was rejected because it
  would hide legitimate findings in other genes (SPG11 here, and GPSM2, PMS2 and
  STK11 for the same phenotype id), and hiding by phenotype id was rejected for the
  same reason. Records whose conditions name only the phenotype and no symbol (two
  1-star records with a breast-ovarian-cancer phenotype id on TMEM132E and on no
  gene) are accepted as 1-star noise: they are below the default star level, and no
  release-specific exclusion list is pinned in the builder.
- **D27. Call quality is built only for findings that survive the gate**, and
  out-of-range `dp`/`gq` values are coerced rather than raising, so no error path can
  depend on a hidden row.

## Owner decisions, post-merge

- **D28 (owner). Keep the redaction, add a narrow way out of it.** D26 stands: the
  condition name is withheld and the finding is kept. But the only existing way to read
  the withheld name is `include_sensitive=True`, which also reveals every finding in
  BRCA1/2 and the rest of the gated set -- a far bigger step than the person asked for,
  and the one thing the gate exists to make deliberate. So the redaction needs its own
  opt-in, independent of the sensitive gate: a caller can ask for unredacted condition
  names on findings in non-gated genes **without** opening the sensitive gate, and
  opening the sensitive gate continues to unredact as it does today. The withheld phrase
  must name the narrow option, not the wide one. This is not a weakening: the condition
  **ids** are already in the response and `MedGen:CN377758` resolves straight back to
  "BRCA2-related cancer predisposition", so today's redaction is a speed bump for a
  reader who did not ask, not a secret -- and a speed bump with no marked way past it is
  just a dead end.
- **D29 (owner). `include_sensitive` defaults to `True`.** The second gate is withdrawn:
  findings in BRCA1/2 and the rest of `SENSITIVE_GENES` are returned by an ordinary call.
  The reasoning that makes this sound rather than merely requested: `clinical_variants` is
  a tool nothing calls incidentally -- no lens, no deck and no summary reaches it -- so
  calling it is already a deliberate act, and the second gate asked the same question a
  second time. What it cost was real: a person who asked for their clinical findings got
  a count instead of the findings, and the way out was a parameter they had to be told
  about. **The gate's machinery stays and still works when a caller passes
  `include_sensitive=False`** -- the counting, the one fixed note, the partner suppression
  and the condition-name redaction with its narrow opt-in -- so a client that wants to
  withhold these genes from a particular conversation still can; it is now a choice the
  caller makes rather than a default they must undo. Consequence that must be handled, not
  assumed: with the default open, the **prompt's single ask is the only place a person is
  told that a clinical finding may name a condition with no effective prevention or
  treatment**, so that ask has to carry what the withdrawn second ask used to, and the
  text must be honest that a client which never loads the prompts never asks at all.

- **Superseded 2026-12-14 by owner decision (`specs/original-feel` O7).** The remaining
  opt-in is withdrawn: the tool description no longer says "use when, and only when, the
  person asks", and the `clinical_check` prompt no longer asks before its first call.
  `clinical_variants` is called whenever a question bears on disease risk, cancer,
  carrier status or what is actionable. D29's reasoning that "the prompt's single ask is
  the only place a person is told" a finding may have no prevention no longer holds;
  what that ask said now opens the report. `include_sensitive=False` is unchanged.

- **Superseded 2026-12-14 by owner decision (`specs/original-feel` O10).** D25's fixed
  safety texts lose their disclaimers and referrals (research-grade, laboratory
  confirmation, "not a diagnosis", genetic professional, counselling). The texts stay
  fixed and pinned, in their new wording.
