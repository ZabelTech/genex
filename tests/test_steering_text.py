"""Guards on the model-facing text: the server INSTRUCTIONS, the tool descriptions and
the prompts. These strings are read by other models as instructions, so they rot
silently when a tool, parameter or lens is renamed. Each test names the failure it
prevents. Hermetic: no database is opened (prompts and descriptions are static text).
"""

from __future__ import annotations

import ast
import asyncio
import json
import os
import re
import subprocess
import sys
import unittest
from pathlib import Path
from unittest import mock

from mcp_server import (
    app, clinical, config, discovery, finer_ancestry, pgx, prompts, scoring, trait_panel,
)
from mcp_server.server import mcp   # registers tools, resources and prompts

_PROMPT_ARGS = {"deep_dive": {"topic": "caffeine"}, "variant_briefing": {"rsid": "rs762551"}}
_OLDER_TOOLS = ("query_variant", "query_findings", "infer_ancestry", "search_literature",
                "polygenic_scores")
_CALL = re.compile(r"\b([a-z][a-z_]*)\(([^()]*)\)")
_KWARG = re.compile(r"\b([a-z_]+)\s*=")
_LENS = re.compile(r"\blens\s*=\s*['\"]([a-z_]+)['\"]")

# ── the surface this text describes (steering-v2 §6 test 1) ──────────────────
# An explicit set, not a derived one: adding or renaming a tool must fail here, so the
# author is forced to look at the text that steers models to it.
EXPECTED_TOOLS = {
    "query_variant", "query_findings", "infer_ancestry", "search_literature",
    "polygenic_scores", "genome_summary", "discover", "clinical_variants",
    "list_vocabulary", "pharmacogenomics", "lineage",
}
# "Use first" marks genome_summary as the entry point (test_summary_hooks pins it too).
_USE_PREFIX = {name: "Use when" for name in EXPECTED_TOOLS} | {
    "genome_summary": "Use first when"}
_NEW_PROMPTS = ("clinical_check", "pharmacy_prep", "deep_ancestry", "trait_to_evidence")
# Each new prompt must name these tools as real `tool(...)` calls (steering-v2 §2).
_PROMPT_TOOLS = {
    "clinical_check": {"clinical_variants", "query_variant", "search_literature"},
    "pharmacy_prep": {"pharmacogenomics"},
    "deep_ancestry": {"infer_ancestry", "lineage"},
    "trait_to_evidence": {"discover", "query_variant", "query_findings",
                          "search_literature"},
}

# Measured ceilings. INSTRUCTIONS is sent every session; GoodBasePrompt is the only
# other place the standing limits are written out in full (D6). Raised from 3,000 and
# 3,800 by original-feel O8: carrying the original Genome Explorer's answer shape in
# the always-on text cost about 1,400 and 400 characters (measured 4,330 and 4,231),
# which the owner accepted. Still a ceiling, so further growth is a decision and not
# drift.
# Raised again 2026-12-14 at the owner's request (original-feel O11): the ceilings are
# this project's own, not a client or protocol limit, and the owner prefers complete
# steering to short steering. 5,000 each; 2,000 per tool description; 18,000 in total.
INSTRUCTIONS_MAX = 5000
GOOD_BASE_PROMPT_MAX = 5000
TOOL_DESCRIPTION_MAX = 2000
# Sum of the 11 whitespace-normalised descriptions. The pre-stream total was 14,200;
# documenting every parameter's default, range and failure (steering-v2 §3 rule 4) cost
# more than the slack available, so the ceiling is the measured figure rounded up and
# the overrun is a named follow-up, not a silent raise.
DESCRIPTIONS_TOTAL_MAX = 18000

_SKILL_DIR = Path(__file__).resolve().parent.parent / "skills" / "genoscope"
# The SKILL.md section that must QUOTE every standing limit (steering-v2 §6 test 10, as
# tightened after D49). It was once allowed to point at the server instructions instead;
# see `test_the_skill_quotes_every_limit_verbatim` for why that branch is gone.
_SKILL_LIMITS_HEADER = "## 9. Limits, always"


def run(coro):
    return asyncio.run(coro)


def _norm(s: str) -> str:
    """Whitespace-normalised text, the same measure the discover description tests use."""
    return " ".join(s.split())


def _sentences(text: str):
    """Sentences of a model-facing text, deterministically (steering-v2 §6).

    Order matters, and is fixed: line-start bullets are split FIRST, on the raw text,
    so a bullet is its own piece; only then is each piece whitespace-normalised and
    split on sentence-ending punctuation. Normalising first would make a line-start
    bullet and an inline " - " dash indistinguishable, and the rule would depend on
    line wrapping. A `basis` prefix ("paper-type proxy:") does not end a sentence.
    """
    out = []
    for piece in re.split(r"(?m)^\s*- ", text):
        piece = _norm(piece)
        if not piece:
            continue
        out.extend(re.split(r"(?<=[.!?;])\s+(?=[A-Z`'\"(])", piece))
    return [s for s in out if s.strip()]


def _has(word: str, text: str) -> bool:
    """Case-insensitive whole-token match of `word` in `text`.

    Lookarounds, not `\\b...\\b`: the three `evidence.basis` prefixes end in a colon,
    and `\\b` after a non-word character asserts the OPPOSITE of what is wanted, so
    `\\bclaim-level:\\b` can never match "claim-level: " at all. `(?!\\w)` is satisfied
    by the space or quote that really follows them.
    """
    return re.search(r"(?<!\w)" + re.escape(word) + r"(?!\w)", text, re.I) is not None


def _blood_group_sentences():
    """The outcome sentences of the `abo_blood_group` panel model that predict a group
    (the two `indeterminate` outcomes word it differently and are not the source)."""
    path = Path(trait_panel.__file__).with_name("traits_panel.json")
    panel = json.loads(path.read_text(encoding="utf-8"))
    entry = next(m for m in panel["models"] if m["id"] == "abo_blood_group")
    return [o["sentence"] for o in entry["outcomes"].values()
            if not o.get("indeterminate")]


# fragment -> (label of its source, callable returning the source strings). D4: the
# honesty rules of the other streams are QUOTED; the test ties each quotation to the
# constant it came from, so rewording the source breaks the build instead of drifting.
LIMIT_FRAGMENTS = (
    ("genetic similarity to a reference set",
     "finer_ancestry.A_PREFIX", lambda: [finer_ancestry.A_PREFIX]),
    ("no samples from large parts of the world",
     "finer_ancestry.B_REGIONS", lambda: [finer_ancestry.B_REGIONS]),
    ("closest to the 1000 Genomes reference samples",
     "finer_ancestry.CLAUSE_PLACED", lambda: [finer_ancestry.CLAUSE_PLACED]),
    ("predicted from DNA, not measured",
     "traits_panel.json abo_blood_group outcomes", _blood_group_sentences),
    ("an assumed reference genotype is a likely answer, not a measured one",
     "prompts._GOOD_BASE_PROMPT honesty rules",
     lambda: [prompts._GOOD_BASE_PROMPT]),
)
# D6: both full statements carry every fragment, plus the dosing rule itself. Since D49
# the skill's own limits section is held to this same list (`SkillTextTests`), so all
# three surfaces quote one source.
BOTH_COPIES = tuple(f for f, _, _ in LIMIT_FRAGMENTS) + (
    "Separate observations from assumptions and inferences",
    "Recommend confirming health or medication decisions with a qualified clinician",
    "Never tell someone to start, stop or change medication")
# Stated in INSTRUCTIONS only: the mechanics a client needs, not the honesty quotations.
INSTRUCTIONS_ONLY = ("no_coverage", "not read", "cannot_see",
                     "clinical_variants", "100,000", "truncated", "response_too_large",
                     "claim-level:", "paper-type proxy:", "score-level:")
_PROXY_WORDING = "judging by the kind of studies cited"
_BASIS_PREFIXES = ("claim-level:", "paper-type proxy:", "score-level:")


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


def _skill_files() -> dict:
    return {p.name: p.read_text(encoding="utf-8")
            for p in (_SKILL_DIR / "SKILL.md", _SKILL_DIR / "recipes.md")}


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
                     "GoodBasePrompt", *_NEW_PROMPTS):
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
    def test_paging_examples_follow_the_generated_call(self):
        for where, text in {**_all_texts(), **_skill_files()}.items():
            self.assertNotRegex(text, r"offset\s*=\s*[1-9]", where)
        for text in (app.INSTRUCTIONS, prompts._GOOD_BASE_PROMPT,
                     _render("fun_traits"), *_skill_files().values()):
            self.assertIn("continuation", text)
            self.assertIn("more_results", text)

    def test_every_called_tool_exists_with_the_named_parameters(self):
        """Why: a renamed tool or parameter leaves text telling models to make calls
        that fail. Every `name(...)` in the text must be a registered tool, and every
        `arg=` inside it one of that tool's parameters."""
        registered = _tools()
        texts = dict(_all_texts())
        texts.update({f"skill:{k}": v for k, v in _skill_files().items()})
        for where, text in texts.items():
            if where.startswith("skill:"):
                text = re.sub(r"```.*?```", "", text, flags=re.S)  # worked-example JSON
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
                self.assertIn(lens, discovery._DISCOVER_LENSES, where)
                seen.add(lens)
        self.assertTrue({"fun", "good_news", "polygenic_extremes"} <= seen)

    def test_instructions_list_every_lens(self):
        """Why: a lens the instructions do not name is a capability no client finds.
        `highlights` is the default and `actionable` was added with it."""
        for lens in discovery._DISCOVER_LENSES:
            self.assertTrue(_has(lens, _norm(app.INSTRUCTIONS)), lens)


class ToolContractTests(unittest.TestCase):
    def test_registered_tools_are_exactly_the_expected_set(self):
        """Why: this is the trip-wire for a tool added or renamed without its steering
        text being written. Every other test in this class then runs over the new tool,
        so the docstring cannot stay silent about it."""
        self.assertEqual(set(_tools()), EXPECTED_TOOLS)

    def test_percentile_descriptions_match_support_gate(self):
        """One threshold governs the rank gate and all three descriptions."""
        tools = _tools()
        tool = tools["polygenic_scores"]
        deck = tools["discover"]
        support = f"{scoring.MIN_SUPPORTED_PERCENT}%"
        self.assertIn(f"at least {support} of published variants observed or supported "
                      "by supplied callable intervals", _norm(tool.description))
        self.assertIn(f"{support} support", _norm(deck.description))
        factor = tool.outputSchema["$defs"]["RiskFactor"]
        self.assertIn(f"A percentile needs {support} support and a current panel",
                      _norm(factor["description"]))

        # Registration builds both descriptions once. Change only the owner in a
        # fresh interpreter so a hard-coded copy cannot pass by coincidence.
        probe = """
import asyncio
import json
from mcp_server import scoring
threshold = scoring.MIN_SUPPORTED_PERCENT
scoring.MIN_SUPPORTED_PERCENT = threshold + 1
from mcp_server.server import mcp
tools = {t.name: t for t in asyncio.run(mcp.list_tools())}
tool = tools["polygenic_scores"]
reasons = [scoring.rank_eligibility(scoring.EvidenceCounts(observed=n), n, 100).reason
           for n in (threshold - 1, threshold, threshold + 1)]
print(json.dumps([tool.description, tools["discover"].description,
                  tool.outputSchema["$defs"]["RiskFactor"]["description"], reasons]))
"""
        result = subprocess.run(
            [sys.executable, "-c", probe], cwd=Path(__file__).resolve().parents[1],
            capture_output=True, text=True, timeout=60)
        self.assertEqual(result.returncode, 0, result.stderr)
        description, discover_description, schema, reasons = json.loads(result.stdout)
        self.assertEqual(reasons, ["insufficient_support", "insufficient_support", None])
        alternate = f"{scoring.MIN_SUPPORTED_PERCENT + 1}%"
        for name, actual, original in (("tool", description, tool.description),
                                      ("discover", discover_description, deck.description),
                                      ("RiskFactor", schema, factor["description"])):
            with self.subTest(description=name):
                self.assertEqual(actual, original.replace(support, alternate))

    def test_score_descriptions_distinguish_withheld_ranks_from_excluded_selection(self):
        tools = _tools()
        for where in ("polygenic_scores", "discover"):
            with self.subTest(where=where):
                text = _norm(tools[where].description)
                for phrase in ("selection_eligible", "rank_withheld_reason",
                               "selection_excluded_reason", "stable", "ranked_excluded"):
                    self.assertTrue(_has(phrase, text), phrase)

    def test_every_description_opens_with_when_to_use_the_tool(self):
        """Why: models pick tools from the first sentence; implementation detail there
        hides when the tool is the right one. genome_summary says "Use first" because
        it is the entry point."""
        for name, t in _tools().items():
            self.assertTrue(_norm(t.description).startswith(_USE_PREFIX[name]),
                            f"{name}: {_norm(t.description)[:60]!r}")

    def test_every_parameter_is_named_with_its_default(self):
        """Why: the schema carries no parameter descriptions (D7 defers that), so the
        docstring is the only place a caller can learn what a parameter does and what
        it does when omitted. A default that is wrong in the text is worse than absent:
        the caller never passes the parameter and never finds out."""
        exempt = []
        for name, t in sorted(_tools().items()):
            d = _norm(t.description)
            for p, schema in t.inputSchema.get("properties", {}).items():
                self.assertIn(f"`{p}`", d, f"{name}.{p} is not documented, backticked")
                if "default" not in schema or schema["default"] is None:
                    exempt.append(f"{name}.{p} (no default)")
                    continue
                dv = schema["default"]
                if isinstance(dv, bool):          # False is satisfied by "false"
                    pat = r"(?<!\w)" + ("true" if dv else "false") + r"(?!\w)"
                elif isinstance(dv, (int, float)):
                    if dv == 0:                   # "0" matches almost any text
                        exempt.append(f"{name}.{p} (zero default)")
                        continue
                    pat = r"(?<![\d.])" + re.escape(str(dv)) + r"(?![\d.])"
                else:                             # quoted or backticked, as a token
                    s = re.escape(str(dv))
                    pat = r"['\"`]" + s + r"['\"`]"
                    if len(str(dv)) > 1:
                        pat += r"|(?<!\w)" + s + r"(?!\w)"
                self.assertRegex(d, re.compile(pat, re.I),
                                 f"{name}.{p}: default {dv!r} is not stated")
        self.assertTrue(exempt)   # visible in the report below
        self.assertEqual(
            sorted(exempt),
            sorted(["clinical_variants.gene (no default)",
                    "clinical_variants.continuation (no default)",
                    "clinical_variants.offset (zero default)",
                    "discover.limit (no default)",
                    "discover.population (no default)",
                    "discover.continuation (no default)",
                    "discover.offset (zero default)",
                    "lineage.population (no default)",
                    "list_vocabulary.contains (no default)",
                    "list_vocabulary.kind (no default)",
                    "list_vocabulary.continuation (no default)",
                    "list_vocabulary.offset (zero default)",
                    "pharmacogenomics.gene (no default)",
                    # 0.0 since 2026-12-13 (owner decision: no quality floor by
                    # default); a zero default cannot be checked by regex, so the
                    # docstring's "0.0" is pinned by test_tool_descriptions_* instead.
                    "polygenic_scores.min_coverage (zero default)",
                    "polygenic_scores.continuation (no default)",
                    "polygenic_scores.offset (zero default)",
                    "polygenic_scores.population (no default)",
                    "polygenic_scores.score_id (no default)",
                    "polygenic_scores.topics (no default)",
                    "polygenic_scores.trait (no default)",
                    "query_findings.chrom (no default)",
                    "query_findings.gene (no default)",
                    "query_findings.genoset (no default)",
                    "query_findings.keyword (no default)",
                    "query_findings.max_magnitude (no default)",
                    "query_findings.min_magnitude (no default)",
                    "query_findings.continuation (no default)",
                    "query_findings.offset (zero default)",
                    "query_findings.population (no default)",
                    "query_findings.repute (no default)",
                    "query_findings.rsid (no default)",
                    "query_variant.chrom (no default)",
                    "query_variant.pos (no default)",
                    "query_variant.rsid (no default)",
                    "search_literature.continuation (no default)",
                    "search_literature.offset (zero default)",
                    "search_literature.pmid (no default)",
                    "search_literature.query (no default)"]),
            "the exempt parameter list changed; check the defaults are still documented")


class LengthBudgetTests(unittest.TestCase):
    def test_instructions_within_budget(self):
        """Why: instructions compete with other servers' for the client's system prompt."""
        self.assertLessEqual(len(app.INSTRUCTIONS), INSTRUCTIONS_MAX)

    def test_tool_descriptions_within_budget(self):
        """Why: every description is loaded into context on every turn; long ones crowd
        out the conversation and bury the rules that matter."""
        for name, t in _tools().items():
            self.assertLessEqual(len(_norm(t.description)), TOOL_DESCRIPTION_MAX, name)

    def test_all_tool_descriptions_together_within_budget(self):
        """Why: the per-tool ceilings do not bound `list_tools`, which ships every
        description on every tool listing. This is the figure a client actually pays."""
        total = sum(len(_norm(t.description)) for t in _tools().values())
        self.assertLessEqual(total, DESCRIPTIONS_TOTAL_MAX, f"total {total}")

    def test_good_base_prompt_within_budget(self):
        self.assertLessEqual(len(prompts._GOOD_BASE_PROMPT), GOOD_BASE_PROMPT_MAX)


class InstructionSubstanceTests(unittest.TestCase):
    def test_instructions_keep_the_hard_rules(self):
        """Why: each rule prevents a real error (missing data read as a negative result,
        correlated odds ratios multiplied, a percentile read as a probability, uncited or
        invented evidence, lay terms that find nothing, invented PRS topics)."""
        text = app.INSTRUCTIONS
        for term in ("no_coverage", "assumed reference", "clump_id", "not a probability",
                     "base_rate", "PMIDs", "subset of PubMed", "clinical name",
                     "genome://prs/topics"):
            self.assertIn(term, text)

    def test_instructions_say_where_to_start_and_how_to_tell(self):
        """Why: without a starting point models guess rsIDs; without the evidence ladder
        they overstate weak findings."""
        text = app.INSTRUCTIONS
        for term in ("genome_summary", "discover()", "`next`", "three to five",
                     "well established", "good evidence", "early or mixed evidence",
                     "D or none unverified", "judging by the kind of studies cited",
                     "evidence_label"):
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


class LimitsPinnedTests(unittest.TestCase):
    """D2 as amended by D6: the standing limits are written out in full in exactly two
    places, and both are pinned to the constants the other streams own. The skill
    repeats them in its own section and is pinned to the same list (`SkillTextTests`)."""

    def test_every_quotation_still_matches_its_source(self):
        """Why: D4 asks for quotations, not paraphrases. If finer_ancestry or the
        blood group prediction is reworded, a paraphrase here would drift silently
        and the model would be told something the tool no longer says."""
        for frag, label, source in LIMIT_FRAGMENTS:
            self.assertTrue(any(_has(frag, _norm(s)) for s in source()),
                            f"{frag!r} no longer occurs in {label}")

    def test_both_full_statements_carry_every_limit(self):
        """Why: D6. The web chat reaches the model only through GoodBasePrompt and never
        sees INSTRUCTIONS, so a limit written once arrives on one path only. Pinning
        both copies to the same fragments is what stops the two from drifting apart."""
        for frag in BOTH_COPIES:
            self.assertTrue(_has(frag, _norm(app.INSTRUCTIONS)),
                            f"INSTRUCTIONS is missing {frag!r}")
            self.assertTrue(_has(frag, _norm(prompts._GOOD_BASE_PROMPT)),
                            f"GoodBasePrompt is missing {frag!r}")

    def test_instructions_carry_the_gates_the_cap_and_the_basis_prefixes(self):
        """Why: these are the mechanics a client cannot guess: which tool is gated, what
        a cut response looks like, and which of the three kinds of grade it is holding."""
        text = _norm(app.INSTRUCTIONS)
        for term in INSTRUCTIONS_ONLY:
            self.assertTrue(_has(term, text), f"INSTRUCTIONS is missing {term!r}")

    def test_the_proxy_wording_is_attached_to_the_proxy_prefix(self):
        """Why: "judging by the kind of studies cited" is true of a `paper-type proxy:`
        grade and FALSE of the other two. Said loose, it either undersells a curated
        claim or oversells a score, which is the exact rot this stream removes."""
        carriers = [s for s in _sentences(app.INSTRUCTIONS)
                    if _has("paper-type proxy:", s)]
        self.assertTrue(carriers, "INSTRUCTIONS no longer names the proxy prefix")
        self.assertTrue(any(_has(_PROXY_WORDING, s) for s in carriers),
                        "the proxy wording is not in the same sentence as its prefix")

    def test_the_cap_number_is_the_configured_default(self):
        """Why: the paging sentence quotes 100,000. If the default moves, the text sends
        clients looking for a boundary that is no longer there."""
        env = {k: v for k, v in os.environ.items()
               if k != "GENOSCOPE_MAX_RESPONSE_CHARS"}
        with mock.patch.dict(os.environ, env, clear=True):
            self.assertEqual(config.max_response_chars(), 100_000)
        self.assertIn("100,000", app.INSTRUCTIONS)

    def test_the_opt_out_names_the_genes_the_code_holds_back(self):
        """Why: the `clinical_variants` description tells a client that
        `include_sensitive=False` hides BRCA1/2 and the neurodegeneration genes. It is an
        option a caller takes (D29), and original-feel O10 took its mention out of
        INSTRUCTIONS, but the sentence is just as falsifiable where it remains: if the
        code's list no longer holds those genes, the text promises a withholding that
        does not happen."""
        for gene in ("BRCA1", "BRCA2"):
            self.assertIn(gene, clinical.SENSITIVE_GENES)
        d = _norm(_tools()["clinical_variants"].description)
        self.assertIn("`include_sensitive` true (false hides BRCA1/2", d)
        self.assertNotIn("include_sensitive", app.INSTRUCTIONS)


class PromptCoverageTests(unittest.TestCase):
    def test_every_new_prompt_names_the_tools_it_runs(self):
        """Why: a prompt that describes a workflow without naming the call is a wish.
        "Names a tool" means one thing only: a `tool(...)` call whose name is
        registered, so the parameter check above applies to every mention."""
        texts = _prompt_texts()
        for name, want in _PROMPT_TOOLS.items():
            named = {m.group(1) for m in _CALL.finditer(texts[name])}
            self.assertTrue(want <= named, f"{name} is missing {sorted(want - named)}")

    def test_the_prompt_set_covers_every_tool(self):
        """Why: a tool no prompt reaches has no entry point a person can pick; it exists
        only for a model that already knows to ask."""
        named = set()
        for text in _prompt_texts().values():
            named |= {m.group(1) for m in _CALL.finditer(text)
                      if m.group(1) in EXPECTED_TOOLS}
        self.assertEqual(named, EXPECTED_TOOLS,
                         f"no prompt calls {sorted(EXPECTED_TOOLS - named)}")

    def test_clinical_check_reports_directly(self):
        """Why: original-feel O7 withdrew D8. The original Genome Explorer answered a
        question about disease-causing variants by answering it; a prompt that first asks
        "do you want me to look?" is the friction the owner asked to remove. So the prompt
        must reach its first `clinical_variants(` call without putting a question to the
        person, and the withdrawn constant must be gone rather than merely unused."""
        text = _render("clinical_check")
        before = text[:text.index("clinical_variants(")]
        self.assertNotIn("?", before, "the prompt still asks before it looks")
        self.assertNotIn("Ask first", text)
        self.assertFalse(hasattr(prompts, "ASK_BEFORE_CLINICAL"))

    def test_clinical_check_still_says_what_a_finding_means_and_honours_an_opt_out(self):
        """Why: removing the question must not remove what it told the person. The report
        still has to say what a clinical finding means (carrier status), what the method
        cannot detect, and what can be done, and keep the one opt-out a person can ask
        for. The answer must also recommend qualified confirmation."""
        text = _render("clinical_check")
        for carried in ("carrier status", "`cannot_see`", "not detected, not absent",
                        "what can be done", "treatment options", "BRCA1/2",
                        "clinical_variants(include_sensitive=False)"):
            self.assertIn(carried, text, f"clinical_check no longer says {carried!r}")
        first = _CALL.search(text[text.index("clinical_variants("):])
        self.assertNotIn("include_sensitive", first.group(0),
                         "the first call should be the plain default")


class DosingIsSourcedTests(unittest.TestCase):
    """original-feel O7: the owner restored the original app's behaviour of reporting
    recommended dose adjustments. What must not come back with it is a dose the MODEL made
    up: a number on a medicine is only ever a published guideline's, reported as such."""

    def test_every_dose_sentence_names_its_source_or_negates(self):
        """Why: a bare "suggest a dose" in steering text invites an invented one. Every
        model-facing sentence that uses a dose word must either tie it to a published
        guideline (CPIC) or be a negation/description ("never an instruction to take a
        dose")."""
        dose = re.compile(r"\bdos(e|es|ing|age)\b", re.I)
        anchors = ("guideline", "guidelines", "CPIC", "never", "not")
        texts = dict(_all_texts())
        texts.update({f"skill:{k}": v for k, v in _skill_files().items()})
        seen = 0
        for where, text in texts.items():
            for s_ in _sentences(text):
                if not dose.search(s_):
                    continue
                seen += 1
                self.assertTrue(any(_has(w, s_) for w in anchors), f"{where}: {s_!r}")
        self.assertGreater(seen, 0, "no text mentions dosing at all; O7 is not carried")

    def test_both_briefings_point_at_published_guidelines_for_dosing(self):
        """Why: the original's report "to bring to my doctor" included recommended dosage
        adjustments. Both full briefings must say where those come from."""
        for where, t in (("INSTRUCTIONS", app.INSTRUCTIONS),
                         ("GoodBasePrompt", prompts._GOOD_BASE_PROMPT)):
            carriers = [x for x in _sentences(t) if re.search(r"\bdosing\b", x)]
            self.assertTrue(carriers, f"{where} no longer mentions dosing guidelines")
            self.assertTrue(all(_has("CPIC", x) for x in carriers), where)


class SkillTextTests(unittest.TestCase):
    def test_the_skill_quotes_every_limit_verbatim(self):
        """Why: the skill is the THIRD place the standing limits are written out, and the
        one a client may load INSTEAD of the server instructions, so a limit missing here
        can be a limit the model never sees.

        This test used to accept "quotes the fragment OR points at the server
        instructions", which made deleting a limit from SKILL.md a green change: §9 says
        "The same text is in the server instructions", so the second branch held
        whatever the first lost. That bypass was tolerable only while the
        medicine-advice filter and the `serious` hold-back stood behind the text. D48
        and D49 removed both, and D49 says the limits are now "the whole of what stands
        between published text and a reader", so the branch is gone and §9 must quote
        each fragment. `test_every_quotation_still_matches_its_source` ties every
        fragment to the constant that owns it, so this pins the skill to the same source
        as `INSTRUCTIONS` and `GoodBasePrompt`: one source, three copies, none able to
        drift or vanish on its own."""
        raw = _skill_files()["SKILL.md"]
        self.assertIn(_SKILL_LIMITS_HEADER, raw,
                      "SKILL.md has no limits section left to pin")
        # The section itself, not the rest of the file: cut at the next `## ` heading, so
        # a limit cannot be satisfied by a sentence that happens to sit in section 12.
        section = _norm(raw.split(_SKILL_LIMITS_HEADER)[-1].split("\n## ")[0])
        for frag in BOTH_COPIES:
            self.assertTrue(_has(frag, section),
                            f"SKILL.md {_SKILL_LIMITS_HEADER!r} is missing {frag!r}")

    def test_the_skill_names_the_three_grade_kinds(self):
        """Why: the `basis` prefixes are vocabulary, not standing limits, so each is
        written where it is explained rather than in the limits section (`score-level:`
        sits in the grade table). This stays a whole-file check, which is all it ever
        was; only the limits above are held to the section."""
        skill = _norm(_skill_files()["SKILL.md"])
        for prefix in _BASIS_PREFIXES:
            self.assertTrue(_has(prefix, skill), f"SKILL.md is missing {prefix!r}")

    def test_no_text_says_judging_by_the_studies_away_from_the_proxy_prefix(self):
        """Why: this is the one paraphrase already known to be false. Keyed to the lens
        it said grade A outside `fun` means strong study types; the merged code keys the
        grade to the `evidence.basis` prefix, and CPIC, GWAS and ClinVar grades are
        claim-level too."""
        texts = dict(_all_texts())
        texts.update({f"skill:{k}": v for k, v in _skill_files().items()})
        for where, text in texts.items():
            for s in _sentences(text):
                if _has("judging by the kind of studies", s) or (
                        "judging by the kind of studies" in s.lower()):
                    self.assertIn("paper-type proxy", s.lower(), f"{where}: {s!r}")

    def test_the_skill_describes_the_current_discover_defaults(self):
        """Why: SKILL.md told readers the default lens was `surprising` with limit 5.
        Both are false: a reader following it opened the wrong deck."""
        skill = _norm(_skill_files()["SKILL.md"])
        self.assertIn("highlights", skill)
        self.assertNotRegex(skill, r"`surprising` \(the default")
        for name in EXPECTED_TOOLS:
            self.assertIn(name, skill, f"SKILL.md does not mention {name}")


class OriginalFeelTests(unittest.TestCase):
    """original-feel O1-O6: the owner prefers how the original Genome Explorer answered.
    Across its 82 stored answers it gave a table in 74, a web Sources section in 74,
    three clickable follow-ups in 58 and a "what you didn't think to ask" section in 48.
    These tests pin that shape into BOTH full briefings, because a client reaches the
    model through only one of them: INSTRUCTIONS on MCP hosts, GoodBasePrompt on the web
    chat (D6). A behaviour written on one path only is a behaviour half the clients lose."""

    def _both(self):
        return {"INSTRUCTIONS": _norm(app.INSTRUCTIONS),
                "GoodBasePrompt": _norm(prompts._GOOD_BASE_PROMPT)}

    def test_both_briefings_match_breadth_to_the_ask(self):
        """Why: O2. Unconditional "three to five" made a request for a full report come
        back as a short story. A report request must get a sectioned answer with tables;
        a browsing question still gets three to five. Both halves must be present, or one
        kind of question is answered in the wrong shape."""
        for where, t in self._both().items():
            self.assertIn("three to five", t, where)
            self.assertIn("every question as a report", t, where)
            self.assertIn("markdown table", t, where)
            self.assertIn("Your genotype", t, where)
            self.assertIn("not a sample", t, where)

    def test_every_search_entry_point_carries_the_privacy_boundary(self):
        """A host can receive only initialization, a selected prompt or the skill."""
        surfaces = {"initialize": mcp._mcp_server.create_initialization_options().instructions,
                    **_prompt_texts(), **_skill_files()}
        for where, text in surfaces.items():
            with self.subTest(where=where):
                text = _norm(text)
                required = ("Skip web search by default", "general public topic",
                            "raw tool outputs", "genotypes", "coordinates",
                            "variant and subject identifiers", "quoted unique text",
                            "combinations that could identify someone",
                            "skip search and explain why", "limitations of genetic testing",
                            "Sources")
                self.assertEqual([phrase for phrase in required if phrase not in text], [])
                self.assertNotIn("every substantive answer", text)

    def test_both_briefings_cover_concrete_options(self):
        """Keep practical information while leaving personal decisions to clinical review."""
        for where, t in self._both().items():
            for term in ("Explain options", "lifestyle", "screening", "supplements",
                         "medicines"):
                self.assertIn(term, t, f"{where} is missing {term!r}")

    def test_no_briefing_reintroduces_the_clinical_gate(self):
        """Recommending confirmation must not stop clients answering directly."""
        texts = dict(_all_texts())
        texts.update({f"skill:{k}": v for k, v in _skill_files().items()})
        for where, text in texts.items():
            t = _norm(text)
            for gone in ("only when the person asks", "and only when",
                         "open with serious disease risk", "lead with serious disease risk",
                         "open a tour with serious", "Ask before going into"):
                self.assertNotIn(gone.lower(), t.lower(), f"{where} still says {gone!r}")

    def test_both_briefings_add_the_what_else_section(self):
        """Why: O4. The section the original closed nearly half its answers with is the
        one that surfaces what a person did not know to ask; it must be named, so it is
        recognisable, and bounded, so it does not become a second list."""
        for where, t in self._both().items():
            self.assertIn("What else this means for you", t, where)
            self.assertIn("one to three", t, where)

    def test_both_briefings_end_with_exactly_three_clickable_follow_ups(self):
        """Why: O5. The original always ended with exactly three [ask: ...] questions its
        frontend made clickable. "Two or three" drifts to two; the count and the exact
        token the frontend parses are both pinned."""
        for where, t in self._both().items():
            self.assertIn("exactly three", t, where)
            self.assertIn("You might also want to ask:", t, where)
        # MCP hosts print the brackets raw, so only the web-chat briefing asks for them
        self.assertIn("[ask: question]", prompts._GOOD_BASE_PROMPT)
        self.assertNotIn("[ask:", app.INSTRUCTIONS)

    def test_both_briefings_address_the_person_by_name(self):
        """Why: O6. The server already appends whose genome it is at initialize; without
        this sentence the model has the name and does not use it."""
        for where, t in self._both().items():
            self.assertIn("by name", t, where)

    def test_the_skill_carries_the_same_answer_shape(self):
        """Why: the skill may be the only text a client loads, so it repeats the shape;
        and it must say the limits still apply, or a reader takes "comprehensive" as
        licence to drop them."""
        skill = _skill_files()["SKILL.md"]
        self.assertIn("### Answer shape (the original feel)", skill)
        section = _norm(skill.split("### Answer shape (the original feel)")[1]
                        .split("### Worked example")[0])
        for term in ("Answer every question as a report", "markdown table", "Your genotype",
                     "by name", "Explain options",
                     "Sources", "What else this means for you", "one to three",
                     "Exactly three", "You might also want to ask:", "[ask: question]",
                     "limits in section 9"):
            self.assertIn(term, section, f"SKILL.md answer shape is missing {term!r}")

    def test_restoring_the_feel_kept_the_limits_that_are_facts_about_the_data(self):
        """Why: O7 and O10 withdrew the restraints and disclaimers, not the facts. A blood
        group is still predicted and not measured, ancestry is still similarity to a reference set,
        an assumed reference is still not a measurement. If an edit to the answer-shape
        text displaced one of those, this is the test that says so."""
        for where, t in self._both().items():
            for frag in BOTH_COPIES:
                self.assertTrue(_has(frag, t), f"{where} lost the limit {frag!r}")


class HostGuidanceTests(unittest.TestCase):
    """O14. These checks cover instructions sent to a host, not generated answers."""

    def test_all_prompt_modes_require_selection_evidence_and_reconnect(self):
        surfaces = {"initialize": mcp._mcp_server.create_initialization_options().instructions,
                    **_prompt_texts(), **_skill_files()}
        for where, text in surfaces.items():
            with self.subTest(where=where):
                text = _norm(text)
                required = ("`selection_eligible` is true", "at most moderate",
                            "no prescribing insight", "reconnect_required", "new MCP session")
                self.assertEqual([phrase for phrase in required if phrase not in text], [])

    def test_pgx_reports_name_site_provenance_and_abstention(self):
        surfaces = {"pharmacy_prep": _render("pharmacy_prep"), **_skill_files()}
        for where, text in surfaces.items():
            with self.subTest(where=where):
                text = _norm(text)
                required = ("`sites_measured`", "`sites_supplied_reference`",
                            "`sites_supplied_explicit`", "`sites_supplied_depth`",
                            "`sites_supplied_unknown`", "`sites_estimated`", "`origin`",
                            "unique best", "up to 20", "ties", "grade B")
                self.assertEqual([phrase for phrase in required if phrase not in text], [])

    def test_no_surface_demands_certainty_or_blocks_confirmation(self):
        fixed = {"pgx.PANEL_SCOPE_NOTE": pgx.PANEL_SCOPE_NOTE,
                 "pgx.CLASSIFICATION_NOTE": pgx.CLASSIFICATION_NOTE,
                 "discovery._PGX_WHY": discovery._PGX_WHY,
                 "clinical.STATEMENT": clinical.STATEMENT,
                 "finer_ancestry.A_PREFIX": finer_ancestry.A_PREFIX}
        fixed.update({f"blood group {i}": s for i, s in enumerate(_blood_group_sentences())})
        for where, text in {**_all_texts(), **_skill_files(), **fixed}.items():
            normalized = _norm(text).lower()
            for phrase in ("state findings as fact", "no disclaimers", "no softening",
                           "only as data quality", "no advice to consult", "do not consult",
                           "no need to confirm", "give a personal dose", "be concrete about what to do"):
                self.assertNotIn(phrase, normalized, where)

    def test_readme_matches_client_guidance(self):
        text = _norm((_SKILL_DIR.parents[1] / "README.md").read_text(encoding="utf-8"))
        for phrase in ("answer directly", "distinguish observations from assumptions",
                       "cite the evidence", "confirm health or medication decisions "
                       "with a qualified clinician and appropriate testing"):
            self.assertIn(phrase, text)

    def test_prompts_work_without_initialize(self):
        """Some clients pass just the selected prompt, even on a health question."""
        for where, text in _prompt_texts().items():
            for phrase in ("Answer directly", "Cite the PMIDs",
                           "Separate observations from assumptions and inferences",
                           "Recommend confirming health or medication decisions "
                           "with a qualified clinician"):
                self.assertIn(phrase, _norm(text), where)

    def test_ambiguity_quality_and_citations_survive_each_briefing(self):
        for where, text in {"initialize": app.INSTRUCTIONS, "GoodBasePrompt": _render("GoodBasePrompt"),
                            "SKILL.md": _skill_files()["SKILL.md"]}.items():
            for phrase in ("unresolved", "evidence grade", "coverage", "call quality",
                           "study size", "no_coverage", "cannot_see", "Cite the PMIDs",
                           "claim-level:", "paper-type proxy:", "score-level:"):
                self.assertIn(phrase, _norm(text), f"{where} lost {phrase!r}")

    def test_no_coverage_leaves_genotype_and_depth_unresolved(self):
        """Shallow and unread intervals share this status. A client may see just one recipe."""
        skill = _skill_files()
        recipes = skill["recipes.md"]
        guidance = {"initialize": mcp._mcp_server.create_initialization_options().instructions,
                    "GoodBasePrompt": _render("GoodBasePrompt"),
                    "trait_to_evidence": _render("trait_to_evidence"),
                    "variant_briefing": _render("variant_briefing"),
                    "SKILL.md": skill["SKILL.md"]}
        for heading in ("One trait from claim to evidence", "Briefing on one variant"):
            guidance[heading] = recipes.split(f"## {heading}")[1].split("\n## ")[0]
        for where, text in guidance.items():
            with self.subTest(where=where):
                text = _norm(text)
                self.assertNotIn("means the site was not read", text)
                self.assertIn("`no_coverage` means insufficient coverage to call", text)
                self.assertIn("The site may be shallowly covered or not read at all", text)
                self.assertIn("The genotype is unknown. Do not exclude the variant", text)
                self.assertIn("or infer exact depth from status alone", text)

    def test_medication_requests_keep_guidance_attributed_and_conditional(self):
        """CPIC can give different guidance for different candidates, or none at all."""
        for where, text in {"initialize": app.INSTRUCTIONS, "GoodBasePrompt": _render("GoodBasePrompt"),
                            "pharmacy_prep": _render("pharmacy_prep"),
                            "pharmacogenomics": _tools()["pharmacogenomics"].description,
                            **_skill_files()}.items():
            for phrase in ("CPIC", "guideline", "qualified clinician",
                           "Never tell someone to start, stop or change medication"):
                self.assertIn(phrase, _norm(text), f"{where} lost {phrase!r}")
            self.assertRegex(_norm(text), r"(?i)separate [^.]*from personal instructions", where)
        for text in (_render("pharmacy_prep"), _tools()["pharmacogenomics"].description,
                     *_skill_files().values()):
            for phrase in ("phenotype_candidates", "ambiguity", "guideline link",
                           "recommendation", "as returned"):
                self.assertIn(phrase, _norm(text))

    def test_clinical_classification_is_distinct_from_personal_health(self):
        for text in (_render("clinical_check"), _tools()["clinical_variants"].description,
                     *_skill_files().values()):
            for phrase in ("ClinVar", "classification", "cannot_see", "not detected",
                           "qualified clinician"):
                self.assertIn(phrase, _norm(text))

    def test_tool_schema_keeps_panel_scope_without_legacy_fields(self):
        self.assertIn("does not rule out variants", pgx.PANEL_SCOPE_NOTE)
        self.assertFalse(hasattr(pgx, "DISCLAIMER"))
        self.assertNotIn("disclaimer", pgx.PgxOut.model_fields)
        self.assertNotIn("discuss_with_clinician", discovery._ACTIONABILITIES)


class SubjectLineTests(unittest.TestCase):
    def test_instructions_never_read_subject_details(self):
        """Hosts can keep initialization text after the active genome changes."""
        with mock.patch.object(config, "genome_demographics") as read:
            got = mcp._mcp_server.create_initialization_options().instructions
        read.assert_not_called()
        self.assertEqual(got, app.INSTRUCTIONS)
        self.assertIn("reconnect_required", got)


if __name__ == "__main__":
    unittest.main()
