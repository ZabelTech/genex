# Brief: steering v2 (stream S8)

Stream S8 of `specs/plans/insight-surface-v2.plan.md`, and the last one. Every other
stream added capability; this one makes an assistant that has never seen this server use
it well on the first try, and stop at the right places.

## Why
The surface grew from six tools to eleven in one batch, and the text that steers a model
through it did not. `mcp_server/app.py::INSTRUCTIONS` still carries a stopgap sentence I
wrote that names four tools; `mcp_server/prompts.py` predates `discover`, the lenses,
`clinical_variants`, `pharmacogenomics`, `lineage` and `list_vocabulary`; several tool
docstrings describe parameters that have since changed meaning. An assistant reading the
server today is told less than the server can do, and is not told where it must not go.

## What to rewrite
1. **`INSTRUCTIONS`** (the server's own briefing): what this server is, that it serves one
   consented person's genome, where to start (`genome_summary`, then `discover`), the lens
   vocabulary, which tools cost seconds rather than milliseconds, the two opt-in gates and
   what they mean, the response cap and how to page, and the standing limits: no medical
   advice, no dosing, never advise changing a medicine, predicted blood group is never used
   for transfusion, ancestry is similarity to reference samples and not identity, absence
   of a variant call on a WGS-like genome is an assumption and not a measurement.
2. **`mcp_server/prompts.py`**: the prompt set an assistant can offer the person. Cover the
   new ground (a first look at the genome, a light run through the fun traits, a careful
   look at the clinical gate, pharmacogenes before a pharmacy conversation, deep ancestry,
   one trait end to end from claim to evidence). Each prompt must name the tools it uses.
3. **Tool docstrings** for every tool and parameter, so the schema alone is enough to call
   each one correctly: what the parameter does, its default, its units, what it costs, and
   the failure the caller should expect rather than guess.
4. **`skills/genoscope/SKILL.md`** (the Claude skill in this repo): bring it up to the new
   surface, including the lenses, the grades and the gates.
5. **`specs/mcp.spec.md`**: one coherent description of the finished surface, with the
   tool table, the lens table, the grade table and the gates in one place.

## Not in scope
- Any behaviour change. This stream changes text, not logic: no new fields, no new
  parameters, no renames. If the right text would require a behaviour change, write it
  down as a follow-up instead of making it.
- `~/.claude/skills`, `/home/robert/auth-mcp`, and the deployment.

## Constraints
- `INSTRUCTIONS` is sent on every session: it must earn its length. Target 2,000-3,000
  characters, and show the measured length in the spec.
- Docstrings are part of the response budget for `list_tools`; keep each one tight and
  measure the total.
- Every claim in the text must be true of the merged code. Read the implementation, not
  the stream specs, and run each example you write.
- Tests: a test that fails when a tool is added or renamed without its docstring being
  updated, a test that pins the limits sentences, and a test that every prompt names
  tools that exist.
