# Brief: original feel

## Why
The owner used two things on the same genome: the original Genome Explorer (a web chat
over `claude -p`, steered by a `CLAUDE.md`, April to June 2026) and this MCP server. The
facts they return are the same. The owner prefers how the original behaved, and asked
for that behaviour to be brought over in full, with the specs changed to match.

## What the original did
Measured on the 58 answers it stored after its follow-up rule existed:

| Trait of an answer | Original |
|---|---|
| Length | median 8,880 characters (quartiles 6,585 to 10,706) |
| Markdown tables | median 3 |
| Headed sections | median 10 |
| Sources section with web links | 54 of 58 |
| "What else this means" section | 48 of 58 |
| Exactly three follow-up questions | 58 of 58 |

It answered every question as a titled report, searched the web on every reply, told the
person what to do (lifestyle, screening, supplements, medicines to raise with a doctor,
dosing guidelines), answered questions about serious findings directly, and used the
person's name.

## What changes
Text only, on every surface a model reads: `app.INSTRUCTIONS`, `prompts.py`, the
`clinical_variants` and `pharmacogenomics` descriptions, `skills/genoscope/`, and the
tests that pin them. No tool, parameter, schema or return field changes. See
`decisions.md` for what is withdrawn and what is kept, and `spec.md` for the measured
result.

## Not in scope
- The original's frontend (starter buttons, clickable follow-ups, streamed tool status).
  A client renders those; the server cannot.
- `~/.claude/skills` (an installed copy of the skill is not updated by this change).
- The production deployment.
