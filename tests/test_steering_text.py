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
import unittest
from pathlib import Path
from unittest import mock

from mcp_server import app, clinical, config, finer_ancestry, pgx, prompts, tools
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
# other place the standing limits are written out in full (D6).
INSTRUCTIONS_MAX = 3000
GOOD_BASE_PROMPT_MAX = 3800
# Sum of the 11 whitespace-normalised descriptions. The pre-stream total was 14,200;
# documenting every parameter's default, range and failure (steering-v2 §3 rule 4) cost
# more than the slack available, so the ceiling is the measured figure rounded up and
# the overrun is a named follow-up, not a silent raise.
DESCRIPTIONS_TOTAL_MAX = 15300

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
    path = Path(tools.__file__).with_name("traits_panel.json")
    panel = json.loads(path.read_text(encoding="utf-8"))
    entry = next(m for m in panel["models"] if m["id"] == "abo_blood_group")
    return [o["sentence"] for o in entry["outcomes"].values()
            if not o.get("indeterminate")]


# fragment -> (label of its source, callable returning the source strings). D4: the
# honesty rules of the other streams are QUOTED; the test ties each quotation to the
# constant it came from, so rewording the source breaks the build instead of drifting.
LIMIT_FRAGMENTS = (
    ("genetic similarity to a reference set, not a statement of identity",
     "finer_ancestry.A_PREFIX", lambda: [finer_ancestry.A_PREFIX]),
    ("no samples from large parts of the world",
     "finer_ancestry.B_REGIONS", lambda: [finer_ancestry.B_REGIONS]),
    ("closest to the 1000 Genomes reference samples",
     "finer_ancestry.CLAUSE_PLACED", lambda: [finer_ancestry.CLAUSE_PLACED]),
    ("never suggest starting, stopping or changing a medicine without a clinician or "
     "pharmacist", "pgx.NEVER_ADVISE", lambda: [pgx.NEVER_ADVISE]),
    ("never use it for transfusion or any medical decision",
     "traits_panel.json abo_blood_group outcomes", _blood_group_sentences),
    ("an assumed reference genotype is a likely answer, not a measured one",
     "prompts._GOOD_BASE_PROMPT honesty rules",
     lambda: [prompts._GOOD_BASE_PROMPT]),
)
# D6: both full statements carry every fragment, plus the dosing rule itself. Since D49
# the skill's own limits section is held to this same list (`SkillTextTests`), so all
# three surfaces quote one source.
BOTH_COPIES = tuple(f for f, _, _ in LIMIT_FRAGMENTS) + ("no dosing",)
# Stated in INSTRUCTIONS only: the mechanics a client needs, not the honesty quotations.
INSTRUCTIONS_ONLY = ("no_coverage", "not read", "no medical advice", "include_sensitive",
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
                self.assertIn(lens, tools._DISCOVER_LENSES, where)
                seen.add(lens)
        self.assertTrue({"fun", "good_news", "polygenic_extremes"} <= seen)

    def test_instructions_list_every_lens(self):
        """Why: a lens the instructions do not name is a capability no client finds.
        `highlights` is the default and `actionable` was added with it."""
        for lens in tools._DISCOVER_LENSES:
            self.assertTrue(_has(lens, _norm(app.INSTRUCTIONS)), lens)


class ToolContractTests(unittest.TestCase):
    def test_registered_tools_are_exactly_the_expected_set(self):
        """Why: this is the trip-wire for a tool added or renamed without its steering
        text being written. Every other test in this class then runs over the new tool,
        so the docstring cannot stay silent about it."""
        self.assertEqual(set(_tools()), EXPECTED_TOOLS)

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
                    "clinical_variants.offset (zero default)",
                    "discover.limit (no default)",
                    "discover.population (no default)",
                    "discover.offset (zero default)",
                    "lineage.population (no default)",
                    "list_vocabulary.contains (no default)",
                    "list_vocabulary.kind (no default)",
                    "list_vocabulary.offset (zero default)",
                    "pharmacogenomics.gene (no default)",
                    # 0.0 since 2026-12-13 (owner decision: no quality floor by
                    # default); a zero default cannot be checked by regex, so the
                    # docstring's "0.0" is pinned by test_tool_descriptions_* instead.
                    "polygenic_scores.min_coverage (zero default)",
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
                    "query_findings.offset (zero default)",
                    "query_findings.population (no default)",
                    "query_findings.repute (no default)",
                    "query_findings.rsid (no default)",
                    "query_variant.chrom (no default)",
                    "query_variant.pos (no default)",
                    "query_variant.rsid (no default)",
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
            budget = 1900 if name == "query_findings" else 1500
            self.assertLessEqual(len(_norm(t.description)), budget, name)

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


class LimitsPinnedTests(unittest.TestCase):
    """D2 as amended by D6: the standing limits are written out in full in exactly two
    places, and both are pinned to the constants the other streams own. The skill
    repeats them in its own section and is pinned to the same list (`SkillTextTests`)."""

    def test_every_quotation_still_matches_its_source(self):
        """Why: D4 asks for quotations, not paraphrases. If finer_ancestry or the
        pharmacogenomics disclaimer is reworded, a paraphrase here would drift silently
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

    def test_the_sensitive_gate_names_the_genes_the_code_holds_back(self):
        """Why: INSTRUCTIONS tells a client that `include_sensitive=False` withholds
        BRCA1/2 and the adult-onset neurodegeneration genes. Since D29 that is an option
        a caller takes rather than a default, but the sentence is just as falsifiable: if
        the code's list no longer holds those genes, the text promises a withholding that
        does not happen."""
        for gene in ("BRCA1", "BRCA2"):
            self.assertIn(gene, clinical.SENSITIVE_GENES)
        self.assertIn("BRCA1/2", app.INSTRUCTIONS)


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

    def test_clinical_check_asks_before_it_looks(self):
        """Why: D8. Picking a prompt from a menu is not the same as asking to see
        clinical findings; a host can invoke a prompt unchosen and a click can be
        accidental. The question must come before the first call, and that first call
        must not open the second gate."""
        text = _render("clinical_check")
        first = _CALL.search(text[text.index("clinical_variants("):])
        i = text.index("clinical_variants(")
        self.assertIn(prompts.ASK_BEFORE_CLINICAL, text)
        self.assertLess(text.index(prompts.ASK_BEFORE_CLINICAL), i,
                        "the first clinical_variants( call precedes the question")
        self.assertNotIn("include_sensitive", first.group(0),
                         "the first call opens the sensitive gate unasked")

    def test_the_single_ask_carries_what_the_withdrawn_second_ask_used_to(self):
        """Why: D29. The second gate is gone, so there is no second question and no
        `include_sensitive=True` to put behind one — the prompt must not offer either,
        or it tells a model to pass a parameter that is already the default.

        What the withdrawn ask carried is the part that must not vanish with it: with the
        gate open, this single question is the only place a person is told that a clinical
        finding may name a condition with no effective prevention or treatment. It must
        say so, name the genes that is true of, and point at a genetic counsellor, all
        before the first call (D8's ordering, pinned by the test above)."""
        text = _render("clinical_check")
        first_call = text.index("clinical_variants(")
        self.assertNotIn("include_sensitive=True", text)
        self.assertIsNone(re.search(r"include_sensitive\s*=\s*True", text))
        ask = text.index(prompts.ASK_BEFORE_CLINICAL)
        for carried in ("cannot be prevented or treated", "BRCA1/2",
                        "adult-onset neurodegeneration", "genetic counsellor"):
            at = text.find(carried)
            self.assertNotEqual(at, -1, f"the single ask no longer says {carried!r}")
            self.assertGreater(at, ask, carried)
            self.assertLess(at, first_call,
                            f"{carried!r} comes after the first clinical_variants( call")
        # the gate survives as something a caller may choose, so the prompt still has to
        # know how to honour "I would rather not see those"
        self.assertIn("clinical_variants(include_sensitive=False)", text)
        self.assertGreater(text.index("clinical_variants(include_sensitive=False)"),
                           first_call)


class NoDosingAdviceTests(unittest.TestCase):
    def test_no_model_facing_sentence_invites_dosing(self):
        """Why: a dose word in steering text is an invitation. The server may say a
        pharmacogene matters; it may never put a number or a change on a medicine. The
        sentence that used to pass this check only through the "not" inside "phenotype"
        is reworded, and polygenic "dosage" is now "effect-allele count", so no
        allow-list is needed."""
        dose = re.compile(r"\bdos(e|es|ing|age)\b", re.I)
        allowed = ("never", "no dosing", "not", "without")
        texts = dict(_all_texts())
        texts.update({f"skill:{k}": v for k, v in _skill_files().items()})
        for where, text in texts.items():
            for s in _sentences(text):
                if not dose.search(s):
                    continue
                self.assertTrue(any(_has(w, s) for w in allowed),
                                f"{where}: {s!r}")

    def test_the_web_search_clause_no_longer_asks_for_dosing_guidance(self):
        """Why: GoodBasePrompt used to send the model looking for "drug-dosing guidance
        for a pharmacogene", which is exactly what the standing limit forbids."""
        for where, text in _all_texts().items():
            self.assertNotIn("current clinical guidelines", text, where)
            self.assertNotIn("drug-dosing guidance", text, where)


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
