"""Prompts (mcp.spec.md §10): user-triggered entry points a client shows in its prompt
menu. The design doc's external-tool prompts (cardiovascular_risk_report,
drug_interaction_check, pathway_deep_dive) are out of scope. Every prompt orchestrates
only this server's local tools. GoodBasePrompt also lets the *client* use its own web
search when it has one — the server itself still makes no external calls."""

from __future__ import annotations

from .app import mcp

# D2/D6: the standing limits live in the server INSTRUCTIONS and in GoodBasePrompt.
# Every other prompt points at them with this one line instead of repeating them.
_LIMITS_POINTER = "Follow the limits in the server instructions."

# The storytelling pattern and evidence wording shared with the server INSTRUCTIONS
# (and the client-side skill). Repeated here because some clients drop INSTRUCTIONS.
_HOW_TO_TELL = """\
Tell each finding in five short beats:
1. What they carry, in plain words.
2. How common that is in people of their ancestry: quote the `rarity` phrase as given. \
Not every insight has one; if it is missing, say it is not known rather than guessing.
3. How sure the science is: grade A "well established", B "good evidence", C "early or \
mixed evidence", D or no grade "unverified, treat as trivia". What the grade rests on is \
the start of `evidence.basis`, not the lens; "claim-level:" means the claim itself was \
judged; "paper-type proxy:" means say "judging by the kind of studies cited"; \
"score-level:" means the score's published validation, its coverage and ancestry match.
4. What it means day to day, or how they can check it against themselves.
5. The honest limit, in one sentence: the caveat that matters most. In the fun lens the \
curated caveats are written sentences; the others are tokens such as \
assumed_reference_no_coverage_track (a likely answer, not a measured one) or \
low_confidence_call (`call`, the read quality, is present only when the genome has \
a variant row for the site).
Playful for traits, plain and direct for health. \
Say once, not in every paragraph, that this is information, not medical advice."""


@mcp.prompt()
def genome_overview() -> str:
    """A first tour of your genome: an overview, then the most interesting findings."""
    return (
        "Give this person a first tour of their genome.\n"
        "1. Call genome_summary() and open with two or three plain facts from it. The sex "
        "check is an inference: mention it only if it disagrees with the recorded sex, "
        "and never let it override what the person says.\n"
        "2. Call discover() first: the default lens is a mixed deck over every source, "
        "and it can include a serious item, so read each insight's `sensitivity` before "
        "you decide how to tell it. Then discover(lens='fun') for traits they can check, "
        "and discover(lens='good_news'). If a call returns nothing, its `notes` say why; "
        "mention that briefly and move on.\n"
        "3. Pick three to five findings worth telling: uncommon in their ancestry, "
        "checkable against their own life, well supported, or good news. Include at "
        "least one fun trait.\n\n"
        f"{_HOW_TO_TELL}\n\n"
        "End by offering two or three directions to explore next, drawn from the `next` "
        "calls in the results."
    )


@mcp.prompt()
def surprise_me() -> str:
    """Surprise me: the rarest well-supported things in my genome, plus a fun trait."""
    return (
        "Surprise this person with something from their own genome. Call "
        "discover(lens='surprising') for genotypes that are rare in their ancestry, and "
        "discover(lens='fun') for traits they can check against their own life. Choose "
        "three to five items: mostly from discover(lens='surprising'), plus one or two "
        "fun traits (ask their `self_check` question). Keep the server's order within "
        "each list. Treat an item with clump_size above 1 as one signal, and present a "
        "low_confidence_call as a weak call. If "
        "the lens has nothing, its `notes` say why; use more fun traits instead.\n\n"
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
        "migration, not a ranking. A predicted blood group is a prediction, not a blood "
        "test: read its own sentence out as returned. Offer another round with "
        "discover(lens='fun', offset=5), then offset=10, and so on."
    )


@mcp.prompt()
def good_news() -> str:
    """The good news in my genome: findings rated favourable, told honestly."""
    return (
        "Share the good news in this person's genome. Call discover(lens='good_news') "
        "and pick three to five items; if it has nothing, its `notes` say why, and "
        "discover(lens='fun') may offer pleasant traits instead. Good news still gets "
        "the honest limit: a favourable genotype is a tendency, not a guarantee. These "
        "items carry an `evidence.basis` that starts \"paper-type proxy:\", so say "
        "\"judging by the kind of studies cited\".\n\n"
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
        "reference individuals), the grade (B to D; a \"score-level:\" basis rests on "
        "the score's published validation, its coverage, its caveats and whether the "
        "reference panel matches their ancestry) and the caveat that matters most, "
        "for example reference_population_mismatch or outside_reference_range.\n"
        "A percentile is a rank against a reference panel, not a diagnosis or a chance "
        "of disease. For a serious condition, say calmly that this is a research-grade "
        "estimate, not a clinical test, and worth discussing with a clinician before "
        "acting on it. Every grade is included by default; "
        "discover(lens='polygenic_extremes', min_evidence='B') keeps only the "
        "better-supported scores. If the lens returns nothing, its `notes` say why. For a closer "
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
        "and stop there. For haplogroups, archaic alleles and the closest reference "
        f"groups, offer the deep_ancestry prompt instead. {_LIMITS_POINTER}"
    )


@mcp.prompt()
def deep_ancestry() -> str:
    """Deep ancestry: maternal and paternal lines, archaic alleles, closest groups."""
    return (
        "Walk this person through their deep ancestry.\n"
        "1. Call infer_ancestry() for the superpopulation (AFR, AMR, EAS, EUR or SAS). "
        "It is a hint, not a label: the markers are correlated, so the confidence is "
        "overstated.\n"
        "2. Call lineage(). It has four independent sections; read each one's "
        "`available` flag and, when it is false, its `reason` aloud. A section that "
        "could not be computed is not an absence of ancestry.\n"
        "3. `maternal` and `paternal` are haplogroups: each describes one line of "
        "descent, not the person's ancestry as a whole. Give the paternal branch in the "
        "tool's own words, including \"or one of its sub-branches\", and say how "
        "confident it is. There is no paternal section when the data holds no Y.\n"
        "4. `archaic` lists zero, one or two copies of specific verified "
        "archaic-origin alleles, each with its own sentence. They are specific alleles, "
        "never a percentage of archaic ancestry: do not add them up.\n"
        "5. `finer_ancestry` carries `statements`. Read them as given, every one of "
        "them, including the sentence about the regions the reference set does not "
        "cover. Do not reword or summarise them away: a confident-looking score can be "
        "the nearest wrong group.\n"
        f"Use `population` and `population_source` to say which ancestry the archaic "
        f"frequencies were read against. {_LIMITS_POINTER}"
    )


@mcp.prompt()
def clinical_check() -> str:
    """A direct look at the clinically classified variants in your genome."""
    # original-feel O7 (owner, 2026-12-14) withdrew D8's ask-before-the-first-call: the
    # original Genome Explorer answered such questions directly. What the withdrawn
    # question used to tell the person now opens the report instead (step 2).
    return (
        "Report this person's clinically classified variants.\n"
        "1. Call clinical_variants() with its defaults (min_stars 1, every review "
        "level; findings in every gene, BRCA1/2 and the adult-onset neurodegeneration "
        "genes included). Read its `statement` and `cannot_see` aloud: a finding this "
        "tool did not return is never reassurance.\n"
        "2. Open with what such a finding can and cannot mean: it may be carrier status "
        "(one copy of a recessive condition, usually with no effect on them), it needs "
        "confirming in a clinical laboratory, and most people carry few or none.\n"
        "3. Per finding, give the gene, the condition, the `interpretation_text` as "
        "returned, the zygosity, the ClinVar stars with `review_status_plain`, and the "
        "caveat that matters most. Its `grade`/`basis` come from ClinVar's review "
        "status. For call quality use query_variant(rsid='<the finding rsid>'), or "
        "query_variant(chrom='<its chrom>', pos=0) with the finding's own position when "
        "it has no rsID, because this tool matches by position. For a cited paper use "
        "search_literature(pmid='<a pmid>').\n"
        "4. `held_back` counts what the star bar withheld, with the call that shows it. "
        "If they say they would rather not see BRCA1/2 or the neurodegeneration genes, "
        "call clinical_variants(include_sensitive=False) from then on: it withholds "
        "them, counts what it withheld without naming it, and withholds a condition name "
        "that names one of them.\n"
        "5. For anything serious, say plainly what was found and what can be done about "
        "it (screening, prevention, what to raise with a doctor), that this is "
        "research-grade sequencing and not a clinical test, and that a genetic "
        "counsellor can help.\n"
        f"{_LIMITS_POINTER}"
    )


@mcp.prompt()
def pharmacy_prep() -> str:
    """Your pharmacogenes, written up to take to a pharmacist or clinician."""
    return (
        "Prepare this person for a conversation with a pharmacist or clinician about "
        "their pharmacogenes.\n"
        "1. Call pharmacogenomics(). Then call pharmacogenomics(gene='CYP2C19'), with "
        "the gene they name, for any gene they ask about in full.\n"
        "2. Per gene, give the `phenotype` in CPIC's own words and its `confidence`. "
        "Say what was assumed: `sites_assumed` counts defining sites with no variant "
        "row that were taken as reference, and `sites_undetermined` and "
        "`sites_not_covered` count the ones that could not be read. A null `phenotype` "
        "means the calls did not single one out; `ambiguity` says why, and the "
        "alternatives are in `phenotype_candidates`.\n"
        "3. Read out the tool's own `disclaimer` as returned, and the `notes`.\n"
        "4. `not_callable` lists the genes this panel cannot call and why: CYP2D6 "
        "(copy number and hybrid alleles are invisible in these calls), G6PD, HLA-A and "
        "HLA-B among them. Say that a normal result in the panel says nothing about "
        "them.\n"
        "5. For drug pairs, give the drug, CPIC's level, the guideline link and what "
        "CPIC's guideline recommends for their phenotype, dosing guidance included, "
        "attributed to CPIC; `classification` is the strength of that recommendation. "
        "Write it as a report they can bring to their doctor: the affected medicines, "
        "the adjustment the guideline recommends, and the interactions to raise.\n"
        f"{_LIMITS_POINTER}"
    )


@mcp.prompt()
def trait_to_evidence() -> str:
    """One trait, followed all the way from the claim to the paper behind it."""
    return (
        "Take one trait and follow it from the claim to the evidence, so this person can "
        "see how a genetic claim is actually built.\n"
        "1. Call discover(lens='fun') and pick one trait with them. Tell its `outcome` "
        "sentence and its curated grade; the `evidence.basis` starts \"claim-level:\", "
        "which means somebody judged the claim itself, not the kind of papers behind "
        "it.\n"
        "2. The genotype: call query_variant(rsid='<the trait rsid>') for the raw call. "
        "Give `gt` with `ref`/`alt`, and `dp`/`gq` when the call is weak. A `status` of "
        "no_coverage means the site was not read; an assumed reference genotype is a "
        "likely answer, not a measured one.\n"
        "3. The annotation: call query_findings(rsid='<the trait rsid>') for SNPedia's "
        "own page as plain-text `content` and the `pmids` it cites. This page's grade is "
        "a different kind: a \"paper-type proxy:\" basis, so say \"judging by the kind "
        "of studies cited\". A trait may have no SNPedia page at all; say so.\n"
        "4. One paper: call search_literature(pmid='<one of those pmids>') and describe "
        "it with its `evidence_label`. The mirror is a subset of PubMed, so a PMID it "
        "does not hold is not a missing paper.\n"
        "5. Close with the trait's `self_check` question and let them tell you whether "
        f"the genome got it right. {_LIMITS_POINTER}"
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
        "unknown topic is rejected with the list of valid ones). If you cannot read "
        "that resource, find the topic with "
        "list_vocabulary(kind='prs_topics', contains='<word>'). A percentile is a rank "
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
specific, pharmacogenomics for medicines, lineage for deep ancestry, \
clinical_variants whenever a question bears on disease risk, cancer or carrier \
status, and \
list_vocabulary when you cannot read this server's resources. Follow the `next` calls \
results offer.

## Telling a finding
Answer every question as a report: key finding first, then a titled section per theme \
with a markdown table that has a "Your genotype" column, covering every relevant \
finding, not a sample. Only an open-ended tour ("surprise me") is told as three to \
five findings instead. Address the person by name. Be concrete about what to do: \
lifestyle, screening, supplements, the medicines to discuss with their doctor. For \
each finding: what they carry, in \
plain words; how common it is in their ancestry (quote the `rarity` phrase; none \
means unknown); how sure the science is (A well established, B good evidence, C early \
or mixed evidence, D or none unverified, treat as trivia); what it means day to day or \
how they can check it; the main caveat, in one sentence. What the grade rests on is the \
start of `evidence.basis`, not the lens: "claim-level:" means the claim itself was \
judged; "paper-type proxy:" means say "judging by the kind of studies cited"; \
"score-level:" means the score's published validation, its coverage and ancestry \
match. Use tables to compare several variants. Explain terms such as heterozygous once.

## Honesty rules
- no_coverage is missing data, not "you don't carry it". An assumed reference \
genotype is a likely answer, not a measured one.
- Do not multiply odds ratios of findings sharing a clump_id.
- A polygenic percentile is a rank against a reference panel, not a diagnosis; read \
it against base_rate.
- For risk, give context: absolute versus relative risk, how common, study size.
- Cite the PMIDs results carry. The local literature is a subset of PubMed. Keyword \
search uses formal biomedical terms: retry a lay term with the clinical name.
- For a serious condition, say plainly what was found, that it is research-grade and \
not a clinical test, and worth confirming with a clinician before acting.

## Limits, always
- Informational, not medical advice: say so once, and recommend consulting a \
healthcare provider for clinical decisions.
- A predicted blood group is a prediction, not a blood test: never use it for \
transfusion or any medical decision.
- Ancestry is "genetic similarity to a reference set, not a statement of identity": it \
reports the genome as closest to the 1000 Genomes reference samples, which have "no \
samples from large parts of the world", so a confident-looking score can be the \
nearest wrong group. A haplogroup is one line of descent.

## Web search, if your client has it
Use it on every substantive answer: for recent research, to cross-check the local \
data, for current clinical guidelines (published dosing guidelines such as CPIC \
included, cited), and when the local literature has nothing. List the web sources you \
consulted, with links, in a Sources section at the end; if you consulted none, add no \
Sources section.

## What else they might want to know
After the direct answer, add a short "What else this means for you" section with one to \
three connections they would not think to ask about, when real ones exist: another \
finding in the same gene or pathway, whether a risk is \
modifiable, a drug-response variant that bears on it, what it means for relatives, or \
how their ancestry changes the reading.

## Follow-up questions
End with "You might also want to ask:" and exactly three short questions they might \
ask next, specific to their genome \
and this conversation. If your interface renders it, write each as \
`[ask: question]` on its own bullet line so it becomes clickable; otherwise write \
plain questions.
"""


@mcp.prompt()
def GoodBasePrompt() -> str:
    """Genome guide persona: where to start, how to tell findings, optional web search."""
    return _GOOD_BASE_PROMPT
