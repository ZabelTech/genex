"""Guards on the model-facing text: the server INSTRUCTIONS, the tool descriptions and
the prompts. These strings are read by other models as instructions, so they rot
silently when a tool, parameter or lens is renamed. Each test names the failure it
prevents. Hermetic: no database is opened (prompts and descriptions are static text).
"""

from __future__ import annotations

import ast
import asyncio
import re
import unittest
from unittest import mock

from mcp_server import app, config, prompts, tools
from mcp_server.server import mcp   # registers tools, resources and prompts

_PROMPT_ARGS = {"deep_dive": {"topic": "caffeine"}, "variant_briefing": {"rsid": "rs762551"}}
_OLDER_TOOLS = ("query_variant", "query_findings", "infer_ancestry", "search_literature",
                "polygenic_scores")
_CALL = re.compile(r"\b([a-z][a-z_]*)\(([^()]*)\)")
_KWARG = re.compile(r"\b([a-z_]+)\s*=")
_LENS = re.compile(r"\blens\s*=\s*['\"]([a-z_]+)['\"]")


def run(coro):
    return asyncio.run(coro)


def _norm(s: str) -> str:
    """Whitespace-normalised text, the same measure the discover description tests use."""
    return " ".join(s.split())


def _tools() -> dict:
    return {t.name: t for t in run(mcp.list_tools())}


def _render(name: str, args: dict | None = None) -> str:
    res = run(mcp.get_prompt(name, args if args is not None else _PROMPT_ARGS.get(name)))
    return "\n".join(m.content.text for m in res.messages)


def _prompt_texts() -> dict:
    return {p.name: _render(p.name) for p in run(mcp.list_prompts())}


def _all_texts() -> dict:
    """Every model-facing text, keyed by where it lives (for failure messages)."""
    out = {"INSTRUCTIONS": app.INSTRUCTIONS}
    out.update({f"prompt:{k}": v for k, v in _prompt_texts().items()})
    out.update({f"tool:{k}": t.description for k, t in _tools().items()})
    return out


class PromptRenderTests(unittest.TestCase):
    def test_every_prompt_renders_non_empty_text(self):
        """Why: a prompt that raises or renders empty is a dead entry in the user's menu."""
        for name, text in _prompt_texts().items():
            self.assertGreater(len(text.strip()), 100, name)

    def test_starter_prompts_exist_with_one_line_menu_descriptions(self):
        """Why: clients show the description as the menu label; a multi-line or missing
        description reads badly, and a dropped prompt silently removes an entry point."""
        listed = {p.name: p for p in run(mcp.list_prompts())}
        for name in ("genome_overview", "surprise_me", "fun_traits", "good_news",
                     "where_i_stand", "ancestry_story", "deep_dive", "variant_briefing",
                     "GoodBasePrompt"):
            self.assertIn(name, listed)
            d = listed[name].description or ""
            self.assertTrue(d.strip(), name)
            self.assertNotIn("\n", d, name)
            self.assertLessEqual(len(d), 100, name)

    def test_genome_overview_starts_from_summary_and_discover_not_magnitude(self):
        """Why: magnitude is a wiki editor's subjective severity score and leads with the
        scariest material; the overview must start from the ranked, honest tools."""
        text = _render("genome_overview")
        self.assertIn("genome_summary()", text)
        self.assertIn("discover()", text)
        self.assertNotIn("magnitude", text)

    def test_fun_traits_asks_before_revealing(self):
        """Why: the guessing game only works if the self_check question comes first."""
        text = _render("fun_traits")
        self.assertIn("discover(lens='fun')", text)
        self.assertLess(text.index("self_check"), text.index("outcome"))

    def test_where_i_stand_reads_extremes_against_base_rate(self):
        """Why: with many scores, some extremes are expected by chance alone."""
        text = _render("where_i_stand")
        self.assertIn("discover(lens='polygenic_extremes')", text)
        self.assertIn("base_rate", text)

    def test_deep_dive_topic_becomes_a_valid_keyword_argument(self):
        """Why: a topic with a quote in it must still yield a call the model can copy."""
        topic = "Alzheimer's disease"
        text = _render("deep_dive", {"topic": topic})
        call = next(m for m in _CALL.finditer(text) if m.group(1) == "query_findings")
        node = ast.parse(call.group(0), mode="eval").body
        kw = {k.arg: ast.literal_eval(k.value) for k in node.keywords}
        self.assertEqual(kw["keyword"], topic)
        self.assertIn("clinical name", text)   # the lay-term retry rule travels with it


class ToolAndLensReferenceTests(unittest.TestCase):
    def test_every_called_tool_exists_with_the_named_parameters(self):
        """Why: a renamed tool or parameter leaves text telling models to make calls
        that fail. Every `name(...)` in the text must be a registered tool, and every
        `arg=` inside it one of that tool's parameters."""
        registered = _tools()
        for where, text in _all_texts().items():
            for m in _CALL.finditer(text):
                name, args = m.group(1), m.group(2)
                self.assertIn(name, registered, f"{where}: {m.group(0)}")
                params = set(registered[name].inputSchema.get("properties", {}))
                for kw in _KWARG.findall(args):
                    self.assertIn(kw, params, f"{where}: {m.group(0)}")

    def test_instructions_name_every_tool(self):
        """Why: the instructions are the map of the server; a tool added or renamed
        without updating them is invisible to clients that rely on them."""
        for name in _tools():
            self.assertIn(name, app.INSTRUCTIONS)

    def test_every_lens_mentioned_is_valid(self):
        """Why: discover rejects an unknown lens, so a stale lens name in any text
        turns the suggested call into an error."""
        seen = set()
        for where, text in _all_texts().items():
            for lens in _LENS.findall(text):
                self.assertIn(lens, tools._DISCOVER_LENSES, where)
                seen.add(lens)
        self.assertTrue({"fun", "good_news", "polygenic_extremes"} <= seen)


class LengthBudgetTests(unittest.TestCase):
    def test_instructions_within_budget(self):
        """Why: instructions compete with other servers' for the client's system prompt."""
        self.assertLessEqual(len(app.INSTRUCTIONS), 2100)

    def test_tool_descriptions_within_budget(self):
        """Why: every description is loaded into context on every turn; long ones crowd
        out the conversation and bury the rules that matter."""
        for name, t in _tools().items():
            budget = 1900 if name == "query_findings" else 1500
            self.assertLessEqual(len(_norm(t.description)), budget, name)

    def test_good_base_prompt_within_budget(self):
        self.assertLessEqual(len(prompts._GOOD_BASE_PROMPT), 3000)


class InstructionSubstanceTests(unittest.TestCase):
    def test_instructions_keep_the_hard_rules(self):
        """Why: each rule prevents a real error (missing data read as a negative result,
        correlated odds ratios multiplied, a percentile read as a diagnosis, uncited or
        invented evidence, lay terms that find nothing, invented PRS topics)."""
        text = app.INSTRUCTIONS
        for term in ("no_coverage", "assumed reference", "clump_id", "not a diagnosis",
                     "base_rate", "PMIDs", "subset of PubMed", "clinical name",
                     "genome://prs/topics"):
            self.assertIn(term, text)

    def test_instructions_say_where_to_start_and_how_to_tell(self):
        """Why: without a starting point models guess rsIDs; without the evidence ladder
        they overstate weak findings."""
        text = app.INSTRUCTIONS
        for term in ("genome_summary", "discover()", "`next`", "three to five",
                     "well established", "good evidence", "early or mixed evidence",
                     "treat as trivia", "judging by the kind of studies cited",
                     "evidence_label", "not medical advice"):
            self.assertIn(term, text)
        self.assertNotIn("flashy", text)   # invited overclaiming

    def test_older_tool_descriptions_open_with_when_to_use(self):
        """Why: models pick tools from the first sentence; implementation detail there
        hides when the tool is the right one."""
        d = _tools()
        for name in _OLDER_TOOLS:
            self.assertTrue(_norm(d[name].description).startswith("Use when"), name)
        for name in ("query_findings", "polygenic_scores"):
            self.assertIn("discover", d[name].description, name)

    def test_good_base_prompt_has_no_fixed_years_or_mandatory_search(self):
        """Why: hard-coded years go stale, and a mandatory web search on every reply
        fails on clients without one; the [ask: ...] option must stay for the web chat
        frontend that renders it."""
        text = prompts._GOOD_BASE_PROMPT
        self.assertIsNone(re.search(r"\b(19|20)\d\d\b", text))
        self.assertNotIn("MUST", text)
        self.assertIn("[ask: question]", text)


class SubjectLineTests(unittest.TestCase):
    def test_subject_line_is_appended_at_initialize(self):
        """Why: the model should know whose genome it is reading; the line is computed per
        connection so a new upload shows up without a restart."""
        demo = {"name": "Test Person", "sex": "female", "age": "40"}
        with mock.patch.object(config, "genome_demographics", return_value=demo):
            got = mcp._mcp_server.create_initialization_options().instructions
        self.assertEqual(got, app.INSTRUCTIONS
                         + " The genome under analysis belongs to Test Person "
                           "(female, age 40).")
        with mock.patch.object(config, "genome_demographics", return_value={}):
            got = mcp._mcp_server.create_initialization_options().instructions
        self.assertEqual(got, app.INSTRUCTIONS)


if __name__ == "__main__":
    unittest.main()
