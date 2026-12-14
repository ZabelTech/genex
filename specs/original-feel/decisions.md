# Decisions: original feel (owner, 2026-12-14)

Binding. These amend `specs/steering-v2` and supersede the parts of it noted below.

- **O1 (owner). Restore the original Genome Explorer's feel.** The genex/genoscope MCP
  answers are factually the same as the original Genome Explorer web app
  (`genome.suurim-moju.com`, `/opt/genome-explorer`, April 2026), but the owner prefers
  how the original behaved. Measured across its 82 stored answers: about 8,000
  characters on average, a markdown table in 74, a Sources section with web links in
  74, three clickable follow-up questions in 58, and a "what you didn't think to ask"
  section in 48. Each answer read as a titled report with a table per section. This
  stream brings that behaviour into the text every client receives.

- **O2. Every answer is a report.** The original answered every question, even a short
  one ("What is my risk wrt alcohol" drew 7,000 characters), as a titled report with a
  table per section and a "Your genotype" column, covering every relevant finding.
  steering-v2's "tell three to five findings, not a list" now applies only to an
  open-ended tour ("surprise me"). Supersedes the unconditional reading of "three to
  five" in steering-v2.

- **O3. Web research on every substantive answer, when the client has it.** The
  original made web search mandatory on every response and listed its sources.
  steering-v2 kept web search optional and narrow ("if your client has it",
  `GoodBasePrompt` only). It is now in `INSTRUCTIONS` too, and asked for on every
  substantive answer, for recent studies, cross-checking the local data and current
  clinical guidelines, ending in a Sources section of the links actually used (none if
  none). It stays conditional on the client having search, because a mandatory call on
  a client with no search tool fails.

- **O4. An unknown-unknowns section on every answer.** The original always closed the
  direct answer with "what else this means for you". steering-v2 had this only in
  `GoodBasePrompt`, as "one or two connections". It is now in `INSTRUCTIONS` as well,
  one to three connections.

- **O5. Three follow-up questions on every answer.** The original always ended with
  "You might also want to ask:" and exactly three `[ask: ...]` questions its frontend
  made clickable. steering-v2 had "two or three", only in `GoodBasePrompt`. It is now
  exactly three under that heading, in `INSTRUCTIONS` as well. The `[ask: ...]` wrapper
  is asked for only in `GoodBasePrompt` (the web chat renders it); an MCP host such as
  claude.ai would print the brackets raw, so `INSTRUCTIONS` asks for plain questions.

- **O6. Address the person by name.** The original injected the user's name into every
  prompt. The server already appends the subject's name to `INSTRUCTIONS` at
  initialize (`app._subject_line`); the text now asks the model to use it.

- **O7 (owner: "bring over everything"). The behavioural restraints are withdrawn; the
  facts about the data stay.** Asked whether the treatment-advice and clinical-gate
  restrictions should be kept or loosened, the owner chose to bring over the original's
  behaviour in full. Withdrawn:
  - *"No medical advice, no dosing" and the never-advise clause* (steering-v2 D2/D4,
    pharmacogenomics D23's steering half, `pgx.NEVER_ADVISE`). The model now gives
    concrete recommendations (lifestyle, screening, supplements, the medicines to discuss
    with a doctor) and reports what published guidelines such as CPIC recommend, dosing
    included, always attributed to the guideline. What replaces the limit is the
    original's own sentence: informational, not medical advice; recommend consulting a
    healthcare provider for clinical decisions.
  - *The clinical ask-first* (steering-v2 D8, `prompts.ASK_BEFORE_CLINICAL`, "call it
    only when the person asks"). `clinical_variants` is called whenever a question bears
    on disease risk, cancer, carrier status or what is actionable, and its findings are
    reported directly. What the withdrawn question told the person (carrier status,
    laboratory confirmation, most people carry few or none) now opens the report.
  - *"Do not open with serious disease risk" and "ask before going into a serious
    finding"* (SKILL.md section 12, the tour prompts).
  Kept, because they are facts about the data and not style: the pharmacogenomics
  response's own `DISCLAIMER` (research-grade, not a clinical test); a predicted blood
  group is not a blood test; ancestry is similarity to a reference set; `no_coverage` is
  unread; an assumed reference is not a measurement; a percentile is not a diagnosis; a
  missing finding is never reassurance. `include_sensitive=False` stays as an option for
  a person who says they would rather not see BRCA1/2 or the neurodegeneration genes.
  A dose the model invents is still out: a test requires every model-facing sentence
  that mentions dosing to name a published guideline.

- **O8. The always-on briefing is allowed to grow.** `INSTRUCTIONS` was held to 3,000
  characters and `GoodBasePrompt` to 3,800 because both are sent every session. Carrying
  O2-O7 costs about 1,400 and 400 characters (measured 4,330 and 4,231). The owner
  accepts that cost for the feel; the ceilings rise to 4,400 and 4,300, and the
  tool-description total is unchanged. A test still fails if either grows past its
  ceiling, so further growth is a decision, not drift.

- **O9. Verified against the original's own answers.** The change is checked by asking
  the deployed server the questions the original app was asked, through `claude -p` with
  only this MCP and web tools, and scoring each answer on the traits measured in the
  original's stored answers (length, tables, sections, Sources, the what-else section,
  three follow-ups). The measurements are recorded in `spec.md`.
