# Decisions: traits-v2 (binding)

Taken by the orchestrator on the research's and the verifier's judgement calls
(`verification.md`, "Judgement calls").

- **D1 (J1). ABO ships, under all six of the verifier's conditions.** Exact match
  of the insertion row; reported only when the genome demonstrably contains
  small-indel calls (decision D2); the ancestry gate (D3); any overlapping
  non-exact row → not determined, and a no-call never defaults to O; the outcome
  sentence is shown whole with its not-a-blood-test line and the assumed-reference
  caveat whenever the result rests on missing rows; fixtures for all table rows,
  unequal B markers, a third allele at each site, and the gate. Label form:
  "Blood group X (predicted)". If any condition cannot be met in the engine, ABO
  is left out of the panel and that is reported.
- **D2. Indel evidence.** A model with an indel site is evaluated only when the
  genome is WGS-like (`_looks_like_wgs`) **and** stores indel rows at all (a named
  minimum count); otherwise the model is "not determined: this upload does not
  show small-insertion/deletion calls".
- **D3. Ancestry gate.** A model may declare the superpopulations in which its rule
  was validated and a gate behaviour. For ABO the gate is as the verified entry
  states (the ambiguous pattern is indeterminate when the inferred ancestry is AFR
  or unknown). This is stricter than the first round's "show with a caveat" rule
  (fun-traits D2), which still applies to everything else: a result outside the
  listed populations is shown with `outside_established_ancestry`.
- **D4 (J2, J3). Models live in a separate `models` list; schema version 2; new
  category `blood_group`.**
- **D5 (J4). Lactase populations: `["EUR"]`** as the verifier set them.
- **D6 (J5). One no-call policy for all models ("monotone"):** if the determined
  sites already force an outcome that no missing site could change, it stands;
  otherwise a no-call, an unexpected allele or conflicting rows at any site means
  "not determined". No ancestry-dependent branch.
- **D7 (J6). Galaxolide is held** and not in the panel.
- **D8 (J7). Photic sneeze ships at grade B, European ancestry only,** with the
  verifier's softened labels and the actual figures in the sentence (about 4 in 10
  versus about 3 in 10), so nobody reads it as a prediction.
- **D9 (J9). The TAS2R38 diplotype and the two-site FUT2 model are adopted** and
  replace the shipped single-SNP entries, keeping the ids `bitter_taste_ptc` and
  `secretor_status_fut2`; the five-site lactase model keeps `lactase_persistence`.
- **D10 (J10). MC1R two-variant wording:** one sentence with the pooled figure and
  the range, per-pair figures in the caveats; the unphased assumption is stated.
- **D11. The orchestrator writes the panel content** from `panel.verified.json`
  after the spec fixes the schema; no converter script is built. The verified
  tables are the test oracle.
- **D12. Escalations.** The owner asked for this batch to run without check-ins.
  Reviewers should raise only escalations that change what the owner gets; the
  orchestrator settles them here.
- **D13. The ancestry-gated ABO pattern gets its own outcome.** The gated row now
  resolves to a new outcome key `indeterminate_b_or_a` whose sentence states why
  (the same pattern can be a B-like O version beside a group A copy in people with
  African ancestry) instead of the generic "rarer versions of the gene" text, which
  contradicted the model's own caveat. Written by the orchestrator; it adds no fact
  that `panel.verified.json` does not state. (Review finding 8.)
- **D14. The ancestry gate opens only on ancestry the server is sure of.** The
  inferred superpopulation is passed to the gate only when the inference is decisive
  (its confidence is high and no appreciable posterior mass sits on AFR); otherwise
  the gate sees "unknown" and the pattern is reported as `indeterminate_b_or_a`. A
  caller-supplied `population` still opens the gate, because that is the caller
  asserting the person's ancestry. Rarity phrases and the
  `outside_established_ancestry` caveat keep using the inferred value as before.
  (Review finding 1: a 0.508/0.492 EUR-over-AFR inference produced "Blood group B
  (predicted)" with no caveat.)
- **D15. A malformed panel entry can never break the lens.** Site positions are
  bounded in both validators (`pos < 2**31`), and no code path in the lens may raise
  out of a worker thread: the undetermined-reason lookup falls back to a fixed token
  instead of a bare `next()`. (Review findings 2 and 7.)

- **Superseded in part 2026-12-14 by owner decision (`specs/original-feel` O10).** Every
  disclaimer, referral and hedge this spec required in tool output is removed; the
  descriptions of data quality stay. `specs/original-feel/decisions.md` O10 lists what
  changed here.
