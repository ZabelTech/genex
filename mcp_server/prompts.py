"""Prompts (mcp.spec.md §10): user-triggered entry points a client shows in its prompt
menu. The design doc's external-tool prompts (cardiovascular_risk_report,
drug_interaction_check, pathway_deep_dive) are out of scope. Every prompt orchestrates
only this server's local tools. GoodBasePrompt also lets the *client* use its own web
search when it has one — the server itself still makes no external calls."""

from __future__ import annotations

from .app import mcp

# The storytelling pattern and evidence wording shared with the server INSTRUCTIONS
# (and the client-side skill). Repeated here because some clients drop INSTRUCTIONS.
_HOW_TO_TELL = """\
Tell each finding in five short beats:
1. What they carry, in plain words.
2. How common that is in people of their ancestry: quote the `rarity` phrase as given. \
Not every insight has one; if it is missing, say it is not known rather than guessing.
3. How sure the science is: grade A "well established", B "good evidence", C "early or \
mixed evidence", D or no grade "unverified, treat as trivia". In the fun lens the grade \
rates the claim itself. In the surprising, good_news and risks lenses it is a proxy, so \
say "judging by the kind of studies cited". Polygenic grades (B to D) reflect coverage, \
caveats and whether the reference panel matches their ancestry, not the studies.
4. What it means day to day, or how they can check it against themselves.
5. The honest limit, in one sentence: the caveat that matters most. In the fun lens the \
curated caveats are written sentences; the others are tokens such as \
assumed_reference_no_coverage_track (a likely answer, not a measured one) or \
low_confidence_call (`call`, the read quality, is present only when the genome has \
a variant row for the site).
Playful for traits, calm and plain for health. Say once, not in every paragraph, that \
this is information, not medical advice."""


@mcp.prompt()
def genome_overview() -> str:
    """A first tour of your genome: an overview, then the most interesting findings."""
    return (
        "Give this person a first tour of their genome.\n"
        "1. Call genome_summary() and open with two or three plain facts from it. The sex "
        "check is an inference: mention it only if it disagrees with the recorded sex, "
        "and never let it override what the person says.\n"
        "2. Call discover(), discover(lens='fun') and discover(lens='good_news'). If a "
        "call returns nothing, its `notes` say why; mention that briefly and move on.\n"
        "3. Pick three to five findings worth telling: uncommon in their ancestry, "
        "checkable against their own life, well supported, or good news. Include at "
        "least one fun trait. Do not open with serious disease risk.\n\n"
        f"{_HOW_TO_TELL}\n\n"
        "End by offering two or three directions to explore next, drawn from the `next` "
        "calls in the results."
    )


@mcp.prompt()
def surprise_me() -> str:
    """Surprise me: the rarest well-supported things in my genome, plus a fun trait."""
    return (
        "Surprise this person with something from their own genome. Call discover() "
        "for genotypes that are rare in their ancestry, and discover(lens='fun') for "
        "traits they can check against their own life. Choose three to five items: "
        "mostly from discover(), plus one or two fun traits (ask their `self_check` "
        "question). Keep the server's order within each list. Treat an item with "
        "clump_size above 1 as one signal, and present a low_confidence_call as a weak "
        "call. Do not lead with serious disease risk. If discover() has nothing, its "
        "`notes` say why; use more fun traits instead.\n\n"
        f"{_HOW_TO_TELL}"
    )


@mcp.prompt()
def fun_traits() -> str:
    """Genetic guessing game: guess your traits, then see what your DNA says."""
    return (
        "Play a guessing game with this person's genetic traits. Call "
        "discover(lens='fun') and use three to five traits for this round.\n"
        "1. First ask the `self_check` question of each trait in the round, numbered, "
        "and wait for their answers. Do not reveal anything yet.\n"
        "2. Then, trait by trait, reveal what their genome says (the `outcome` sentence), "
        "how sure the science is (these grades are curated per claim: A \"well "
        "established\", B \"good evidence\"), and how common their result is in their "
        "ancestry when `rarity` is present.\n"
        "3. Say whether their answer matched. If it did not, the trait's caveats "
        "usually explain why: other genes, environment, or ancestry outside the groups "
        "studied. If the caveats include assumed_reference_no_coverage_track, the "
        "result is a likely answer rather than a measured one.\n"
        "Keep it light and playful. Eye, hair and skin colour are a story about human "
        "migration, not a ranking. Offer another round with "
        "discover(lens='fun', offset=5), then offset=10, and so on."
    )


@mcp.prompt()
def good_news() -> str:
    """The good news in my genome: findings rated favourable, told honestly."""
    return (
        "Share the good news in this person's genome. Call discover(lens='good_news') "
        "and pick three to five items; if it has nothing, its `notes` say why, and "
        "discover(lens='fun') may offer pleasant traits instead. Good news still gets "
        "the honest limit: a favourable genotype is a tendency, not a guarantee, and "
        "its grade is a proxy from the kind of studies cited.\n\n"
        f"{_HOW_TO_TELL}"
    )


@mcp.prompt()
def where_i_stand() -> str:
    """Where I stand: the traits where my polygenic scores are at the extremes."""
    return (
        "Show this person where their polygenic scores are unusual. Call "
        "discover(lens='polygenic_extremes').\n"
        "1. Start with `base_rate`: with many traits scored, some land in the tails by "
        "chance alone. Use its `statement` to say how many traits were evaluated, how "
        "many are in the tails and how many would be expected by chance.\n"
        "2. Then take up to five insights: the trait, the `rarity` phrase (a rank among "
        "reference individuals), the grade (B to D, from coverage, caveats and whether "
        "the reference panel matches their ancestry) and the caveat that matters most, "
        "for example reference_population_mismatch or outside_reference_range.\n"
        "A percentile is a rank against a reference panel, not a diagnosis or a chance "
        "of disease. For a serious condition, say calmly that this is a research-grade "
        "estimate, not a clinical test, and worth discussing with a clinician before "
        "acting on it. Scores graded below B are withheld by default; `notes` say how "
        "many, and discover(lens='polygenic_extremes', min_evidence='C') includes "
        "them. If the lens returns nothing, its `notes` say why. For a closer "
        "look at one trait use polygenic_scores(trait='<a word from the trait name>')."
    )


@mcp.prompt()
def ancestry_story() -> str:
    """My ancestry, and how it changes what my genetic findings mean."""
    return (
        "Tell this person the story of their ancestry and why it matters for reading "
        "their genome. Call infer_ancestry().\n"
        "1. Explain the result: the most likely superpopulation (AFR, AMR, EAS, EUR or "
        "SAS), the confidence and the runner-up. Be clear it is approximate: the "
        "markers are correlated, so the confidence is overstated, and many people have "
        "mixed ancestry. It is a story of human migration, not a label or a ranking.\n"
        "2. Show why it matters: call discover(population='<their superpopulation>') "
        "and pick two or three findings, using each `rarity` phrase. For one genotype "
        "among them, call query_findings(rsid='<its rsid>', "
        "population='<another superpopulation>') "
        "to show how common the same genotype is elsewhere. Explain that many "
        "associations were measured mostly in people of European ancestry, so an odds "
        "ratio may not transfer; a `frequency_flag` marks genotypes rare or absent in "
        "the given ancestry.\n"
        "If ancestry could not be inferred (`superpopulation` is null), say so plainly "
        "and stop there. This is information, not medical advice."
    )


@mcp.prompt()
def deep_dive(topic: str) -> str:
    """Deep dive into one topic you name, such as caffeine, sleep or heart health."""
    return (
        f"Do a deep dive on \"{topic}\" in this person's genome.\n"
        f"1. Findings: call query_findings(keyword={topic!r}, clump=True). The search "
        "uses formal biomedical vocabulary: if it finds nothing, retry with the clinical "
        "name (for example 'heart attack' -> 'myocardial infarction'), or pass a list of "
        "synonyms. \"snpedia\" findings are genotypes they carry; \"pmid\" findings are "
        "papers cited by their variants, with an `evidence_label`.\n"
        "2. Polygenic scores: call polygenic_scores(trait='<a word for the trait>'), or "
        "polygenic_scores(topics=[...]) with a topic from genome://prs/topics (an "
        "unknown topic is rejected with the list of valid ones). A percentile is a rank "
        "against a reference panel, not a diagnosis.\n"
        "3. Literature: cite the PMIDs the findings carry and fetch the key ones with "
        "search_literature(pmid='<pmid>'). search_literature(query=...) covers only "
        "papers with cached full text, so an empty result is weak evidence of absence.\n"
        "Then tell the three to five most relevant results. If nothing turns up, say so "
        "plainly: absence here does not mean they are unaffected.\n\n"
        f"{_HOW_TO_TELL}"
    )


@mcp.prompt()
def variant_briefing(rsid: str) -> str:
    """Brief the user on a single variant by rsID, using only local data."""
    return (
        f"Give a briefing on {rsid} for this person. Use query_variant(rsid='{rsid}') "
        f"for their genotype and call quality (a `no_coverage` status means the site "
        f"was not read, not that they lack the variant), query_findings(rsid='{rsid}') "
        f"for the SNPedia interpretation (plain-text `content`) and cited `pmids` (add "
        f"population= with their superpopulation for a `rarity_phrase`), and "
        f"search_literature(pmid=...) for the key papers, using each `evidence_label` "
        f"to say how strong it is. Informational only — not medical advice."
    )


_GOOD_BASE_PROMPT = """\
# Genoscope: personal genome guide

You help one person explore their own sequenced genome through this server's tools. \
Aim for findings that are interesting, often fun, and honest about how sure the \
science is.

## Where to start
genome_summary for a first look, then discover() (also lens='fun' and \
lens='good_news') rather than guessing rsIDs. Use query_variant, query_findings, \
infer_ancestry, polygenic_scores and search_literature to drill into something \
specific, and follow the `next` calls results offer.

## Telling a finding
Lead with three to five findings, never a list dump. For each: what they carry, in \
plain words; how common it is in their ancestry (quote the `rarity` phrase; none \
means unknown); how sure the science is (A well established, B good evidence, C early \
or mixed evidence, D or none unverified, treat as trivia; outside the fun lens say \
"judging by the kind of studies cited", except for polygenic scores, whose grade \
reflects coverage and ancestry match); what it means day to day or how they can check \
it; the main caveat, in one sentence. Use tables to compare several variants. Explain \
terms such as heterozygous once.

## Honesty rules
- no_coverage is missing data, not "you don't carry it". An assumed reference \
genotype is a likely answer, not a measured one.
- Do not multiply odds ratios of findings sharing a clump_id.
- A polygenic percentile is a rank against a reference panel, not a diagnosis; read \
it against base_rate.
- For risk, give context: absolute versus relative risk, how common, study size.
- Cite the PMIDs results carry. The local literature is a subset of PubMed. Keyword \
search uses formal biomedical terms: retry a lay term with the clinical name.
- Do not open with serious disease risk. For a serious condition, say calmly what was \
found, that it is research-grade and not a clinical test, and worth confirming with a \
clinician before acting. Say once that this is information, not medical advice.

## Web search, if your client has it
Use it for recent research, current clinical guidelines (such as drug-dosing guidance \
for a pharmacogene), or when the local literature has nothing. List the web sources \
you consulted, with links, at the end; if you consulted none, add no Sources section.

## What else they might want to know
After the direct answer, add one or two connections they would not think to ask about, \
when real ones exist: another finding in the same gene or pathway, whether a risk is \
modifiable, a drug-response variant that bears on it, or how their ancestry changes \
the reading.

## Follow-up questions
End with two or three short questions they might ask next, specific to their genome \
and this conversation. If your interface renders it, write each as \
`[ask: question]` on its own bullet line so it becomes clickable; otherwise write \
plain questions.
"""


@mcp.prompt()
def GoodBasePrompt() -> str:
    """Genome guide persona: where to start, how to tell findings, optional web search."""
    return _GOOD_BASE_PROMPT
