# Decisions: steering v2 (binding; settled by the orchestrator, owner may veto)

**Amended 19 December 2026.** [Owner decision O14](../original-feel/decisions.md)
supersedes the guidance in D2 and the later O7 and O10 amendments where they
conflict. Distinguish observations from assumptions, attribute published
guidance and recommend qualified confirmation for health and medication
decisions. Preserve the limitations attached to each result.

- **D1. Text only.** No logic, parameter or schema change in this stream. Anything the
  text cannot honestly describe becomes a named follow-up, not a quiet edit.
- **D2. The limits are stated once, in `INSTRUCTIONS`, in plain sentences**, and the
  per-tool text points at them rather than repeating them, except where a tool's own
  response must carry a disclaimer it already carries today (pharmacogenomics, predicted
  blood group, clinical findings). Duplicated boilerplate in every docstring would eat
  the budget and get stale.
  **Superseded in part 2026-12-14 by owner decision (`specs/original-feel` O7):** the
  "no medical advice, no dosing" and never-advise limits are withdrawn; the model
  gives concrete recommendations and reports published dosing guidelines, attributed.
  The limits that are facts about the data (blood group, ancestry, assumed reference)
  stay, and stay quoted.
- **D3. `INSTRUCTIONS` names the order to work in** (`genome_summary` -> `discover` ->
  the specific tool), because the measured cost differences are large (milliseconds for
  the panel tools, seconds for literature and the live summary) and a model that starts
  with the expensive tool makes the server look slow.
- **D4. The honesty rules of the other streams are quoted, not paraphrased**: the
  finer-ancestry wording (closest reference samples, and the parts of the world the
  reference lacks), the assumed-reference rule, the "predicted, never for transfusion"
  rule, and "never advise changing a medicine". A paraphrase that drifts is worse than a
  quotation that is dull.
- **D5. One prompt per use the surface actually supports**, no aspirational prompts: if
  a prompt cannot be run end to end on the real genome, it does not ship.
- **D6 (spec open question 1). D2 is amended: the standing limits are repeated in
  `GoodBasePrompt` as well.** D2's "state them once" was written to prevent drift, not to
  win an argument about duplication, and it turns out to cost more than it saves: the web
  chat reaches the model only through `GoodBasePrompt` and never sees `INSTRUCTIONS`, so
  under D2 as written the dosing and transfusion limits would never arrive on that path
  at all. A rule a client never receives is worse than a rule written twice. Add the new
  limits there (about 600 characters, raising that ceiling to about 3,700) and pin both
  copies to the same source fragments in a test, so the two cannot drift -- which is the
  risk D2 actually cared about. Per-tool text still points at the limits rather than
  repeating them; only these two full statements exist.
- **D7 (spec open question 2). Parameter documentation stays in the docstrings for now.**
  D1 forbids a schema change in this stream, and `Annotated[..., Field(description=...)]`
  on every parameter would alter the published `inputSchema` and the tests that pin it.
  The brief's goal -- the schema alone is enough to call each tool correctly -- is
  therefore only partly met, and that is recorded as a named follow-up rather than
  quietly dropped: it is mechanical work, better done once the text has settled, and it
  belongs in a stream that is allowed to change the schema.
- **D8 (spec open question 3). The clinical prompt asks before the first call.** Choosing
  a prompt from a menu is not the same as a person asking to see clinical findings: a host
  or an assistant can invoke a prompt without the person having chosen it, and a menu
  click can be accidental. One question is cheap, and it is where the person learns what a
  clinical finding can and cannot mean before they are looking at one. The second ask
  before `include_sensitive=True` stays regardless.
  **Amended by clinical-variants D29 (owner):** `include_sensitive` now defaults to
  `True`, so there is no second ask to keep; the last sentence above is withdrawn, and
  `prompts.ASK_BEFORE_SENSITIVE` is removed with it. The first ask stays exactly as D8
  requires (before the first `clinical_variants` call) and now carries what both asks
  used to, including that a finding may name a condition with no effective prevention or
  treatment. Consequently `specs/steering-v2/spec.md` §6 test 6f, its §5 prompt summary
  and its quoted `INSTRUCTIONS` "Gates" block describe a gate that no longer exists.
  **Withdrawn 2026-12-14 by owner decision (`specs/original-feel` O7):** the first ask
  goes too. `clinical_check` calls `clinical_variants` directly and opens its report with
  what the question used to say; `prompts.ASK_BEFORE_CLINICAL` is removed.
  **Superseded further 2026-12-14 (`specs/original-feel` O10):** every disclaimer and
  hedge is removed; the quoted limits that remain are quality descriptions only.
