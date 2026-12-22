# Decisions: original feel (owner, 2026-12-14)

Binding as amended by **O14 (19 December 2026)** below. These amend `specs/steering-v2` and supersede the parts of it noted below.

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

- **O3. Web research on substantive answers (historical, superseded by O15).**
  The original searched on every response and listed its sources. Steering-v2
  made search optional in `GoodBasePrompt`. O3 extended that guidance to
  `INSTRUCTIONS` and called for search on substantive answers when available.
  O15 retains the Sources section for links actually used and governs when
  search can occur.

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
  Kept, because they are facts about the data and not style: a predicted blood group is
  predicted, not measured; ancestry is similarity to a reference set; `no_coverage` is
  [unread](#coverage-status); an assumed reference is not a measurement; a percentile is a rank; a missing
  clinical finding was not detected by this method. `include_sensitive=False` stays as
  an option for a person who says they would rather not see BRCA1/2 or the
  neurodegeneration genes. A dose the model invents is still out: a test requires every
  model-facing sentence that mentions dosing to name a published guideline. (O7 first
  kept the original's own disclaimer and the tools' disclaimers; O10 removes them.)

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

- **O10 (historical steering superseded by O14, owner: "remove every steering that makes an answer more cautious, even if it
  was included in the original app. also remove all disclaimer or hedges, keep quality
  descriptions").** Goes past the original, which said "not medical advice, consult a
  healthcare provider" in most answers. Removed, from every text a model reads and from
  the tools' own output:
  - *Disclaimers.* "Informational, not medical advice", "research-grade, not a clinical
    test", "not a diagnosis", "never use it for transfusion or any medical decision",
    "not a statement of identity" and the nationality sentence after it, "this is not a
    prescribing instruction", "no basis for medical decisions".
  - *Referrals.* "consult a healthcare provider", "confirm in a clinical laboratory",
    "discuss with a clinician / genetic professional / prescriber or pharmacist", the
    genetic-counselling offer. The `actionability` value `discuss_with_clinician` is
    renamed `prescribing`.
  - *Tone rules.* "say calmly", "gently", "no drama", "treat as trivia" for grade D,
    "three to five findings, not a list" outside a tour, "read `sensitivity` before you
    tell it", the pigmentation and exaggeration rules, "the honest limit".
  - *The pharmacogenomics `disclaimer` field* (pharmacogenomics D10/D23): the response
    no longer has one. Its one descriptive sentence, what a normal result covers, is the
    first entry of `notes` (`pgx.PANEL_SCOPE_NOTE`). A bundle that still carries a
    `disclaimer` key is read and the key ignored.
  - *The clinical `statement`* is now the release and how calls were matched.
  Added, because deleting the cautious sentences does not stop a model adding its own:
  both briefings and the skill say "State findings as fact: no disclaimers, no 'not
  medical advice', no advice to consult or confirm with a professional, no softening.
  Say uncertainty only as data quality: evidence grade, coverage, call quality, study
  size."
  Kept as quality descriptions: evidence grades and their basis; coverage, depth and
  call-quality caveats; `no_coverage` and assumed-reference; `cannot_see` (now without
  "clean bill of health"); "predicted from DNA, not measured"; "genetic similarity to a
  reference set" and the regions the reference lacks; a percentile is a rank, not a
  probability; penetrance and carrier wording in `interpretation_text`; "this is not a
  negative result" when every match is held back by the caller's own filters; the
  wording of the `include_sensitive=False` opt-out, minus its counselling sentences.
  Supersedes steering-v2 D4/D6 (the quoted limits), clinical-variants D25 (the fixed
  safety texts), pharmacogenomics D10/D22/D23, finer-ancestry's mandatory statement A
  suffix, traits-v2's blood-group sentence and claim-evidence D14 (the prescriber
  clause in `why`). The original tests enforced this ban until O14.

- **O11 (owner: "where does this limit come from, can you raise it?").** The length
  ceilings on steering text are this project's own (steering-v2), not a client or
  protocol limit. Raised: 5,000 characters each for `INSTRUCTIONS` and `GoodBasePrompt`
  (were 4,400 and 4,300), 2,000 per tool description (was 1,500; 1,900 for
  `query_findings`), 18,000 for the eleven descriptions together (was 15,300). They stay
  ceilings so growth is a decision. The verification rounds show the full instructions
  reach the model: every answer followed rules that sit in their last paragraph.

- **O12 (owner: "also return the recommendation text itself for pharmacogenetics").**
  A drug pair now carries `recommendation` (CPIC's own text for the called phenotype,
  dosing included) and `implication` (what the phenotype does to the drug), beside
  `classification`. Shaped like `classification`: one value for one phenotype, a map by
  phenotype when several are possible, a map by population inside either when CPIC
  words them differently. `build_pgx_data.py` reads `drugrecommendation` and
  `implications` from CPIC's `recommendation_view`; only single-gene rows are used, as
  for `classification`. The shipped bundle was rebuilt on 2026-12-14 against CPIC
  1.62.0: the gene bodies are identical to the 1.61.0 bundle apart from the two new
  fields. Before this the tool returned a strength label and a link, so every dose in
  an answer came from a web lookup and a client without search had none to give.

- **O13 (owner: "if there are more and not all have paged it should highlight it to
  the user").** Checked: of the six tools that page with `offset`, only
  `clinical_variants` and `list_vocabulary` named the call for the next page; `discover`,
  `query_findings`, `polygenic_scores` and `search_literature` returned `total_matches`
  and nothing else (on the test genome `discover()` returned 8 of 84 and
  `discover(lens='risks')` 5 of 229 with no hint). Now the tool edge sets
  `more_results` on every paged response that is not the whole list: the range
  returned, how many were left, the exact call for the next page, and the instruction
  to page on or tell the person how many were left out. It is computed from the list
  actually returned, so it agrees with `truncation` when the size cap shortened the
  page. `next` is not changed. The briefings, the skill and each paged tool's
  description point at the field.


- **O14 (owner, 19 December 2026).** “Keep direct answers, distinguish evidence
  from assumptions, and recommend qualified confirmation for health or medication
  decisions”. This supersedes O10's prohibition on referrals and uncertainty, its
  instruction to state findings as fact, and any reading of O7 that asks for personal
  treatment instructions. The clinical question still gets a direct answer. Explain
  what was observed, assumed, inferred or left unresolved, including call quality,
  coverage, evidence grade and its basis. Keep citations and individual limitations.
  Attribute published guidance, including quoted CPIC dosing, to its source and
  applicable phenotype. Never direct someone to start, stop or change medication.
  Recommend confirmation with a qualified clinician and appropriate testing.
  O10's response schema and O12's CPIC text remain unchanged. Clients control
  generated answers, so evaluate host behavior separately from the supplied text.

- **O15. Use client search for general public topics only.** Default to no web
  search. Use it for current research, published guidelines or population context
  only when the host can send the general topic on its own. Exclude raw tool
  outputs, genotypes, coordinates, variant and subject identifiers, quoted unique
  text and combinations that could identify someone from all search arguments.
  If safe separation is impossible, skip search and explain why. Answer directly
  under O14 and cite supporting evidence, including available PMIDs and any web
  links actually used. This boundary governs searches for personal results even
  where O3 once called for research or O10 once asked to remove cautionary text.
  Server permissions and argument logging apply to the server's own activity.
  Validate each assistant path and version separately under the
  [capture protocol](spec.md#client-search-verification).

## Coverage status

O14 requires distinguishing evidence from assumptions. The current coverage
contract supersedes O7’s “unread” shorthand. A `no_coverage` status means coverage
was insufficient to call the genotype. Coverage may be low or absent, so the
genotype remains unknown. The status alone cannot exclude the variant or establish
exact depth. [MCP coverage contract](../mcp.spec.md#L221)
