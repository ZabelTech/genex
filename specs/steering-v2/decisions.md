# Decisions: steering v2 (binding; settled by the orchestrator, owner may veto)

- **D1. Text only.** No logic, parameter or schema change in this stream. Anything the
  text cannot honestly describe becomes a named follow-up, not a quiet edit.
- **D2. The limits are stated once, in `INSTRUCTIONS`, in plain sentences**, and the
  per-tool text points at them rather than repeating them, except where a tool's own
  response must carry a disclaimer it already carries today (pharmacogenomics, predicted
  blood group, clinical findings). Duplicated boilerplate in every docstring would eat
  the budget and get stale.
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
