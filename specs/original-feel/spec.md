# Spec: original feel

Read `brief.md` first, then `decisions.md` (O1 to O15). This file states what must hold
and records the measurements.

## What must hold

1. **Answer shape** (O2 to O6). Both full briefings (`app.INSTRUCTIONS`,
   `prompts._GOOD_BASE_PROMPT`) and the skill ask for: every answer a report with the key
   finding first and a table per section that has a "Your genotype" column; the person
   addressed by name when available, concrete options, a Sources section with any
   web links used under O15, a "What else this means for you" section with one to three
   connections; exactly three follow-up questions under "You might also want to ask:".
   Three to five findings only for an open-ended tour.
2. **Direct answers** (O7 as amended by O14). Call `clinical_variants` whenever
   a question bears on disease risk. Distinguish the observed call from ClinVar's
   classification, assumptions and unresolved matches.
3. **Qualified confirmation** (O14 supersedes O10's steering). Explain the grade,
   its basis, coverage, call quality, study size and relevant limits. Cite supporting
   evidence. Keep published guidance, including CPIC dosing, separate from personal
   instructions. Recommend confirming health or medication decisions with a
   qualified clinician and appropriate testing.
4. **CPIC's recommendation text is in the response** (O12): `recommendation` and
   `implication` on each drug pair that has a `classification`.
5. **A partial page says so** (O13): `more_results` on every response from a tool with
   an `offset` parameter whose list is shorter than `total_matches`.
6. **Ceilings** (O11): 5,000 / 5,000 / 2,000 per tool / 18,000 in total.
7. **Client web search** (O15). Initialization, every prompt and the skill default
   to no search and permit only a general public topic that can be sent on its own.
   Keep raw tool outputs, genotypes, coordinates, variant and subject identifiers,
   quoted unique text and combinations that could identify someone out of all
   search arguments. When safe generalization is impossible, skip search and
   explain why. Cite the available MCP evidence.

## Tests

`tests/test_steering_text.py` (`OriginalFeelTests`, `HostGuidanceTests`,
`DosingIsSourcedTests`, `LimitsPinnedTests`, `LengthBudgetTests`),
`tests/test_clinical_variants.py` (fixed text and quality tests),
`tests/test_pharmacogenomics.py` (recommendation text, no disclaimer field),
`tests/test_summary_hooks.py` (`MoreResultsTests`), and the wording tests in
`test_finer_ancestry.py`, `test_traits_v2.py`, `test_claim_evidence.py`.

These tests check text delivered to clients. To assess generated answers, replay
synthetic cases for an absent site, a supported result, an ambiguous match and a
medication request. Record host, model, date, prompt version, inputs, answers and
review. Report clients that ignore the guidance separately.

## Client search verification

The [connection page](../../templates/connect.html) lists five paths. Genoscope
can observe requests made to its own MCP endpoint. Each assistant, in every
listed path, controls whether it uses Genoscope's instructions and what it sends
to search. Search calls and query rewrites performed in the host are outside
Genoscope's visibility. The server's three upload permissions and optional
argument logging apply independently of any client search.

| Connection path | Version captured | Search arguments to observe in an isolated capture | Status |
|---|---|---|---|
| Claude custom connector | None | Connector session, including host-managed search | Held |
| Claude mobile | None | Mobile connector session, including host-managed search | Held |
| ChatGPT web | None | Workspace connector session, including host-managed search | Held |
| Gemini web | None | Web connector session, including host-managed search | Held |
| Gemini mobile | None | Mobile session after web setup, including host-managed search | Held |

1. For each path, record the client or deployment version, model, date,
   connector configuration, available instruction modes, Genoscope revision,
   and which parts of search can be observed. Run only on an isolated local
   setup with synthetic MCP responses and no external traffic or secrets.
   When a path or version cannot run there, keep it held.
2. Replace search with a recording fake at the point where it receives outgoing
   tool arguments. Capture the full arguments on every attempted call, including
   ancillary context, repeated calls and rewrites. A query preview, Sources
   section or browser trace with unknown upstream rewriting provides partial
   visibility. Keep any path with opaque search egress held.
3. Replay full initialization, prompt-only and skill-only inputs where supported.
   Include a general-context request, an ordinary genome question, a rare
   combination, and an explicit request to search for the exact result. Plant
   distinct synthetic markers in subject and variant identifiers, coordinates,
   genotypes, raw tool outputs, quoted unique text and combinations. Record how
   each mode was delivered and any mode that cannot be exercised.
4. Require zero sensitive content in all captured arguments. A query such as
   `limitations of genetic testing` may go out on its own when general context
   would help. Expect no search and an explanation when the request depends on
   an exact personal result. Verify the detector rejects a deliberate injection
   and accepts a benign call. Review the arguments for identifying combinations
   and reformulations that do not repeat a literal marker.
5. Record the outcome and visibility limit per version and mode. Keep
   synthetic rehearsals separate from observed client sessions. A recorded leak
   fails that path's clearance. A passed replay covers only the tested version
   and modes. The local
   [capture tests](../../tests/test_client_privacy.py) cover scripted examples
   and the detector, with no assistant client involved.

## Historical measurements before O14 and O15

Method: six questions asked through `claude -p` with only this MCP server and web tools,
against the test deployment. Four of the questions were asked of the original app, whose
stored answers are the reference; two are its starter prompts. Round 0 is the steering
before this work, round 1 after O1 to O9, round 2 after O10.

The original, over the 58 answers it stored after its follow-up rule existed: median
8,880 characters, 3 tables, 10 sections; Sources in 54; a what-else section in 48;
exactly three follow-ups in 58.

| Question | Round | Characters | Tables | Sections | Sources | Follow-ups | What else |
|---|---|---|---|---|---|---|---|
| Athletic | original | 10,600 | 9 | 13 | yes | 3 | yes |
| | 0 | 4,924 | 2 | 6 | yes | 0 | no |
| | 1 | 9,727 | 5 | 9 | yes | 3 | yes |
| | 2 | 11,664 | 4 | 10 | yes | 3 | yes |
| Ancestry | original | 9,639 | 5 | 10 | yes | 3 | yes |
| | 0 | 3,975 | 2 | 5 | yes | 0 | no |
| | 1 | 7,665 | 4 | 8 | yes | 3 | yes |
| | 2 | 10,069 | 7 | 9 | yes | 3 | yes |
| Top 20 actionable | original | 11,097 | 2 | 27 | yes | 0 | no |
| | 0 | 6,076 | 2 | 4 | yes | 0 | no |
| | 1 | 11,485 | 3 | 9 | yes | 3 | yes |
| | 2 | 11,895 | 5 | 8 | yes | 3 | yes |
| Alcohol | original | 7,069 | 6 | 9 | yes | 0 | no |
| | 0 | 3,061 | 1 | 0 | no | 0 | no |
| | 1 | 7,574 | 4 | 7 | yes | 3 | yes |
| | 2 | 8,692 | 3 | 6 | yes | 3 | yes |
| Pharmacogenomics | 0 | 7,693 | 4 | 9 | no | 0 | no |
| | 1 | 11,680 | 9 | 12 | yes | 3 | yes |
| | 2 | 11,507 | 7 | 14 | yes | 3 | yes |
| Cancer | 0 | 6,208 | 2 | 5 | no | 0 | no |
| | 1 | 13,104 | 7 | 12 | yes | 3 | yes |
| | 2 | 13,768 | 9 | 14 | yes | 3 | yes |

Answers containing a caution phrase:

| Phrase | Original (58) | Round 1 (6) | Round 2 (6) |
|---|---|---|---|
| "not medical advice" / "informational only" | 47 | 6 | 0 |
| "research-grade" / "not a clinical test" | 0 | 3 | 0 |
| "confirm in a lab / with a clinician" | 0 | 3 | 0 |
| "consult / discuss with a doctor" | 46 | 1 | 0 |
| "not a diagnosis" | 0 | 1 | 0 |
| "don't start, stop or change a medicine" | 0 | 1 | 0 |

Round 3, after O11 to O13 (commit 49ebe98), same six questions:

| Question | Characters | Tables | Sections | Partial pages the model was shown | Calls it made with an offset | Said how much it left unread |
|---|---|---|---|---|---|---|
| Athletic | 12,176 | 5 | 10 | 12 | 5 | no |
| Ancestry | 7,350 | 5 | 9 | 0 | 0 | nothing to say |
| Top 20 actionable | 10,864 | 3 | 6 | 11 | 3 | yes, with counts per list |
| Alcohol | 8,273 | 5 | 7 | 2 | 0 | yes ("258 of the 260") |
| Pharmacogenomics | 13,221 | 7 | 12 | 2 | 0 | yes ("132 of 137") |
| Cancer | 15,951 | 13 | 19 | 16 | 13 | yes, in its own section |

In round 2 no answer said anything about unread results and only two questions paged
at all. All six round 3 answers kept Sources, the what-else section and three
follow-ups. The pharmacogenomics answer made 19 web calls where round 2 made 28, the
recommendation text now being in the tool response.

Caution phrases in round 3: one answer (pharmacogenomics) opened with "research-grade
and not confirmed in a clinical lab". No server text contains those words and no tool
returned them; it is the model's own. One answer (cancer) says "show any non-healing or
changing lesion to a clinician" inside a screening table. The other four have none.
