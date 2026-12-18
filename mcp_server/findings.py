"""SNPedia results, genosets, citation matching and finding pagination."""

from __future__ import annotations

import asyncio
import json
import re
import sqlite3
import string
from contextlib import closing

from . import (ancestry_inference, availability, call_quality, config, coordinates,
               genotype_calls, retrieval)
from .coverage import chrom_key
from .errors import GenoscopeError, NotFound
from .genotypes import COMPLEMENT, gt_alleles
from .rarity import rarity_phrase
from .schemas import CallQuality, Finding, FindingsOut
from .sqlite_checks import has_table


_GENOSET = re.compile(r"gs(\d+)", re.IGNORECASE | re.ASCII)


def _norm_genoset(v) -> str | None:
    """The canonical genoset id (`gs123`) for a caller-supplied value, or None when the
    value is not one.

    D47: STRICT where `coordinates.norm_rsid` is deliberately permissive. `coordinates.norm_rsid` SEARCHES for
    trailing digits, so `gs1` becomes `rs1` — a confident answer about an unrelated
    variant, which is the silent wrongness D45 exists to prevent and the reason the
    genoset parameter cannot be routed through it. So the whole value must be `gs` and
    digits: no prefixless digits (a pasted rsID's digits would resolve to a real but
    unrelated genoset), no `rs`, nothing embedded in other text. Case is free, because
    the catalog writes the id `gs123` and its page title `Gs123`."""
    m = _GENOSET.fullmatch(str(v or "").strip())
    if m:
        try:
            return f"gs{int(m.group(1))}"
        except ValueError:  # Python's integer conversion limit
            pass
    return None


def _wikitext(raw_json) -> str | None:
    try:
        j = json.loads(raw_json)
    except (json.JSONDecodeError, TypeError):
        return None
    revs = j.get("revisions") or []
    if not revs:
        return None
    r = revs[0]
    return r.get("*") or r.get("slots", {}).get("main", {}).get("*")


# Each key ends with `id` so the order is TOTAL (deterministic ties) — required for
# stable offset pagination: without it, tied findings could reshuffle between pages.
_ORDER = {
    "magnitude_desc": lambda f: (-(f.magnitude or 0.0), f.id),
    "magnitude_asc": lambda f: ((f.magnitude or 0.0), f.id),
    "gene": lambda f: ((f.gene or ""), f.id),
    "chrom_pos": lambda f: (str(f.chrom), f.pos or 0, f.id),
}


async def query_findings(rsid: str | None = None, gene: str | None = None,
                         chrom: str | None = None,
                         min_magnitude: float | None = None,
                         max_magnitude: float | None = None,
                         repute: str | None = None,
                         keyword: list[str] | str | None = None,
                         limit: int = 25, offset: int = 0,
                         order_by: str = "magnitude_desc",
                         clump: bool = False,
                         include_retracted: bool = True,
                         population: str | None = None,
                         genoset: str | None = None) -> FindingsOut:
    if order_by not in _ORDER:
        raise GenoscopeError(f"invalid order_by; choose one of {list(_ORDER)}")
    if repute and repute.lower() in ("good", "bad"):
        repute = repute.capitalize()  # SNPedia's genotype lookup is case-sensitive
    if rsid is not None:
        rsid = coordinates.public_rsid(rsid)
    gs = None
    if genoset is not None:
        # D47. Strict, and refused rather than reinterpreted beside a site filter: both
        # halves exist so this parameter can never become the silently-wrong call D45
        # describes (`rsid='gs1'` answering about rs1).
        gs = _norm_genoset(genoset)
        if gs is None:
            raise GenoscopeError(f"invalid genoset {genoset!r}; a genoset id is 'gs' "
                                 "and digits", suggestion="e.g. genoset='gs123'")
        if rsid or gene or chrom:
            raise GenoscopeError(
                "genoset cannot be combined with rsid, gene or chrom: a genoset is a "
                "rule over several variants, so a single-site filter selects nothing",
                suggestion=f"query_findings(genoset={gs!r})")
    limit = max(1, min(int(limit), 100))
    offset = max(0, int(offset))
    out = await asyncio.to_thread(
        _query_findings, rsid, gene, chrom, min_magnitude, max_magnitude,
        repute, keyword, limit, offset, order_by, clump, include_retracted,
        population, gs)
    if retrieval.terms(keyword) and out.total_matches == 0:
        out.suggestion = retrieval.reformulate_suggestion(keyword)
    return out


def _ld_population(population):
    return (population or "EUR").strip().upper()


def _load_ld_blocks(sn, population=None):
    """Return one population's blocks, {} if missing or None for conflicting maps."""
    if not has_table(sn, "ld_blocks"):
        return {}
    rows = sn.execute("SELECT chrom,start,end,block_id,population FROM ld_blocks "
                      "WHERE trim(population, ?)=? COLLATE NOCASE",
                      (string.whitespace, _ld_population(population)))
    blocks = {}
    labels = set()
    for r in rows:
        # Legacy imports could keep both EUR and eur. There is no timestamp
        # to identify the current map, so never merge the two sets of blocks.
        labels.add(r["population"])
        if len(labels) > 1:
            return None
        blocks.setdefault(chrom_key(r["chrom"]), []).append(
            (r["start"], r["end"], r["block_id"]))
    return blocks


def _clump_key(f, blocks):
    """An uncovered marker has no known LD block, even if another shares its gene."""
    chrom = chrom_key(f.chrom)
    for s, e, bid in blocks.get(chrom, []):
        if f.pos is not None and s <= f.pos <= e:
            return ("block", chrom, bid)  # block IDs can restart on each chromosome
    return None


def assign_clumps(findings, blocks, population):
    """Stamp only mapped findings, returning a warning for sites left ungrouped."""
    from collections import Counter
    if not findings:
        return None
    if blocks is None:
        return (f"Conflicting {_ld_population(population)} LD maps. SNPedia genotype "
                "findings are ungrouped until this population is reimported.")
    keys = [_clump_key(f, blocks) for f in findings]
    sizes, ids = Counter(keys), {}
    for f, k in zip(findings, keys):
        if k is None:
            continue
        f.clump_id = ids.setdefault(k, len(ids))
        f.clump_size = sizes[k]
    if None in sizes:
        pop = _ld_population(population)
        if not blocks:
            return f"No {pop} LD map is available. SNPedia genotype findings are ungrouped."
        return f"Genotype findings outside the {pop} LD map are ungrouped."
    return None


def _collapse_clumps(findings):
    """One lead per clump (highest magnitude); the lead lists its suppressed
    members + a note. Findings must already carry clump_id (via assign_clumps)."""
    groups, leads = {}, []
    for f in findings:
        if f.clump_id is None:
            leads.append(f)
        else:
            groups.setdefault(f.clump_id, []).append(f)
    for members in groups.values():
        members.sort(key=lambda f: (-(f.magnitude or 0.0), f.id))
        lead = members[0]
        if len(members) > 1:
            lead.clump_members = sorted(m.id for m in members[1:])
            lead.clump_note = (f"{len(members)} correlated findings in this LD "
                               "block/locus — treat as one signal; do not multiply "
                               "their odds ratios")
        leads.append(lead)
    return leads


def findings_pmids(sn, rsids):
    """rsid -> sorted distinct SNPedia-cited PMIDs, for the given rsIDs (mcp.spec.md
    §8). Joins each rsID's SNPedia page (title 'Rs<digits>') to
    `snpedia_references`, so a finding ships with its evidence
    handles. {} if the citation tables aren't present."""
    if not (has_table(sn, "snpedia_references") and has_table(sn, "snpedia_pages")):
        return {}
    title_to_rsid = {f"Rs{r[2:]}": r for r in rsids}
    titles, out = list(title_to_rsid), {}
    for i in range(0, len(titles), 900):
        chunk = titles[i:i + 900]
        ph = ",".join("?" * len(chunk))
        for row in sn.execute(
                f"SELECT p.title AS title, r.pmid AS pmid FROM snpedia_pages p "
                "JOIN snpedia_references r ON r.page_id=p.page_id "
                f"WHERE p.title IN ({ph}) AND r.pmid IS NOT NULL AND r.pmid<>''",
                chunk):
            rs = title_to_rsid.get(row["title"])
            if rs:
                out.setdefault(rs, set()).add(str(row["pmid"]))
    return {k: sorted(v) for k, v in out.items()}


def _snpedia_keyword_rsids(sn, keyword) -> set:
    """rsIDs whose SNPedia annotation matches `keyword` — its genotype `summary`
    OR its page (matched over the EXTRACTED wikitext via `snpedia_fts`, not
    raw_json; relevance-ranking spec §5). Membership only — order is irrelevant
    here (query_findings keeps its own order_by). Routing the page leg through
    the FTS index matches real prose (porter-stemmed) instead of raw_json keys/
    markup: better recall, fewer false positives. Falls back to the raw_json LIKE
    scan when `snpedia_fts` is absent. The abstract layer is handled separately
    (a cited paper whose abstract matches becomes its own type='pmid' finding).
    `keyword` is str | list[str]: list items are OR'd, whitespace within an item is
    AND (the page leg) / a substring (the summary leg) — see `retrieval.fts_query`/`retrieval.like_or`."""
    terms = retrieval.terms(keyword)
    if not terms:
        return set()
    rsids = set()
    sclause, sparams = retrieval.like_or(terms, "summary")
    for (r,) in sn.execute(
            f"SELECT DISTINCT rsid FROM genotype_attrs WHERE {sclause}", sparams):
        if r:
            rsids.add(r)
    if has_table(sn, "snpedia_fts"):
        match = retrieval.fts_query(keyword)
        if match:
            try:
                for (rsid,) in sn.execute(
                        "SELECT rsid FROM snpedia_fts WHERE snpedia_fts MATCH ?",
                        (match,)):
                    rr = coordinates.exact_rsid(rsid)
                    if rr:
                        rsids.add(rr)
            except sqlite3.OperationalError:
                pass  # malformed MATCH -> no page-text matches (summary leg stands)
    elif has_table(sn, "snpedia_pages"):
        pclause, pparams = retrieval.like_or(terms, "title", "raw_json")
        for (title,) in sn.execute(
                f"SELECT title FROM snpedia_pages WHERE {pclause}", pparams):
            rr = coordinates.exact_rsid(title)
            if rr:
                rsids.add(rr)
    return rsids


def _mesh_match_pmids(pm, keyword) -> set | None:
    """PMIDs whose MeSH descriptors match `keyword` — curated-vocabulary recall
    (mesh-enrichment spec, Consumer A: tag match, not thesaurus expansion). Prefers
    the `mesh_fts` index (porter-stemmed, AND-tokenized via `retrieval.fts_query`, same
    surface as the title/abstract search); falls back to a token-AND LIKE over the
    `mesh` table when the index isn't built. Returns the matching PMID set, an empty
    set when the keyword has no usable tokens, or None when the corpus carries no
    MeSH data at all (so the caller skips the MeSH leg rather than claiming a miss)."""
    if has_table(pm, "mesh_fts"):
        m = retrieval.fts_query(keyword)
        if not m:
            return set()
        try:
            return {r[0] for r in pm.execute(
                "SELECT pmid FROM mesh_fts WHERE mesh_fts MATCH ?", (m,))}
        except sqlite3.OperationalError:
            pass  # malformed MATCH -> fall through to the LIKE scan
    if has_table(pm, "mesh"):
        # per item: token-AND over descriptor; items OR'd (mirrors retrieval.fts_query).
        groups, params = [], []
        for item in retrieval.terms(keyword):
            toks = [t for t in re.split(r"\s+", item) if t]
            if not toks:
                continue
            groups.append("(" + " AND ".join(["descriptor LIKE ?"] * len(toks)) + ")")
            params += [f"%{t}%" for t in toks]
        if not groups:
            return set()
        return {r[0] for r in pm.execute(
            f"SELECT DISTINCT pmid FROM mesh WHERE {' OR '.join(groups)}", params)}
    return None


def _pmid_findings(carried, keyword, include_retracted=True):
    """type='pmid' findings: papers cited by the user's carried variants whose title
    or abstract matches `keyword` — OR whose MeSH descriptors match it (curated-
    vocabulary recall, mesh-enrichment spec; `_mesh_match_pmids`). Each is anchored
    to a carried variant (variant_id, the highest-magnitude one citing it); content =
    the abstract; year/journal/
    pub_types/evidence_tier carry the evidence signal. `pmids` (this paper's own
    reference list) is deferred until reference extraction (mcp.spec.md §8) — null
    for now. Retracted papers are returned by default and flagged `retracted`
    (include_retracted=False drops them and counts them instead). `keyword` is
    str | list[str]: list items OR'd, whitespace within an item
    AND (MeSH) / a substring (title/abstract). Returns (findings, retracted_excluded)."""
    terms = retrieval.terms(keyword)
    if not carried or not terms:
        return [], 0
    anchor = {}  # rsid -> carried finding to anchor to (highest magnitude)
    for f in carried:
        cur = anchor.get(f.id)
        if cur is None or (f.magnitude or 0.0) > (cur.magnitude or 0.0):
            anchor[f.id] = f
    titles = {f"Rs{r[2:]}": r for r in anchor}
    cited = {}  # pmid -> set(rsid) of carried variants citing it
    with closing(config.connect_ro("snpedia")) as sn:
        if not (has_table(sn, "snpedia_pages")
                and has_table(sn, "snpedia_references")):
            return [], 0
        page_rsid = {}  # page_id -> rsid
        tl = list(titles)
        for i in range(0, len(tl), 900):
            ch = tl[i:i + 900]; ph = ",".join("?" * len(ch))
            for row in sn.execute(f"SELECT page_id,title FROM snpedia_pages "
                                  f"WHERE title IN ({ph})", ch):
                rr = titles.get(row["title"])
                if rr:
                    page_rsid[row["page_id"]] = rr
        pids = list(page_rsid)
        for i in range(0, len(pids), 900):
            ch = pids[i:i + 900]; ph = ",".join("?" * len(ch))
            for row in sn.execute("SELECT page_id,pmid FROM snpedia_references "
                                  f"WHERE page_id IN ({ph}) AND pmid IS NOT NULL "
                                  "AND pmid<>''", ch):
                rr = page_rsid.get(row["page_id"])
                if rr:
                    cited.setdefault(str(row["pmid"]), set()).add(rr)
    if not cited:
        return [], 0
    meta, ptypes = {}, {}
    retracted_excluded = 0
    allp = sorted(cited)
    try:
        with retrieval.pubmed() as pm:
            # MeSH-tag recall: cited papers whose descriptors match the keyword, even
            # when the title/abstract don't (mesh-enrichment spec). Scoped to the
            # cited set so the per-batch predicate stays bounded.
            mesh_hit = _mesh_match_pmids(pm, keyword)
            mesh_hit = (mesh_hit & set(cited)) if mesh_hit else set()
            like_clause, like_params = retrieval.like_or(terms, "abstract", "title")
            for i in range(0, len(allp), 900):
                ch = allp[i:i + 900]; ph = ",".join("?" * len(ch))
                mh = [p for p in ch if p in mesh_hit]
                cond = like_clause
                params = [*ch, *like_params]
                if mh:
                    cond += f" OR pmid IN ({','.join('?' * len(mh))})"
                    params += mh
                for r in pm.execute(
                        "SELECT pmid,title,abstract,year,journal,evidence_tier,retracted FROM articles "
                        f"WHERE pmid IN ({ph}) AND ({cond})", params):
                    retracted = retrieval.row_retracted(r)
                    if retracted and not include_retracted:
                        retracted_excluded += 1
                        continue
                    meta[str(r["pmid"])] = (
                        r["title"], r["abstract"], r["year"], r["journal"],
                        r["evidence_tier"], retracted)
            if meta and has_table(pm, "pub_types"):
                matched = sorted(meta)
                for i in range(0, len(matched), 900):
                    ch = matched[i:i + 900]; ph = ",".join("?" * len(ch))
                    for r in pm.execute("SELECT pmid,pub_type FROM pub_types "
                                        f"WHERE pmid IN ({ph})", ch):
                        ptypes.setdefault(str(r["pmid"]), []).append(r["pub_type"])
    except NotFound:
        return [], 0
    out = []
    for pmid in sorted(meta):
        title, abstract, year, journal, tier, retracted = meta[pmid]
        a = min((anchor[r] for r in cited[pmid]),
                key=lambda f: (-(f.magnitude or 0.0), f.id))
        out.append(Finding(
            type="pmid", id=pmid, variant_id=a.id, summary=title, content=abstract,
            pmids=None, gene=a.gene, chrom=a.chrom, pos=a.pos, genotype=a.genotype,
            year=year, journal=journal, pub_types=ptypes.get(pmid) or None,
            evidence_tier=tier, evidence_label=retrieval.tier_label(tier),
            retracted=retracted))
    return out, retracted_excluded


def _attach_content_and_pmids(snpedia_findings):
    """For type='snpedia' findings (the returned set): content = the SNPedia page
    prose as plain text (`_wikitext_to_text`, always), pmids = the page's cited PMIDs (evidence handles)."""
    if not snpedia_findings:
        return
    by_title = {f"Rs{f.id[2:]}": f for f in snpedia_findings}
    with closing(config.connect_ro("snpedia")) as sn:
        if has_table(sn, "snpedia_pages"):
            tl = list(by_title)
            for i in range(0, len(tl), 900):
                ch = tl[i:i + 900]; ph = ",".join("?" * len(ch))
                for row in sn.execute("SELECT title,raw_json FROM snpedia_pages "
                                      f"WHERE title IN ({ph})", ch):
                    f = by_title.get(row["title"])
                    if f:
                        f.content = _wikitext_to_text(_wikitext(row["raw_json"]))
        pmids = findings_pmids(sn, [f.id for f in snpedia_findings])
    for f in snpedia_findings:
        f.pmids = pmids.get(f.id)


# ─── genosets: SNPedia boolean rules over multiple genotypes ─────────────────
_GS_ATOM = re.compile(r"(rs\d+|gs\d+|i\d+)", re.I)


def _parse_criteria(s, i=0):
    """Parse a genoset /criteria expression into a node, returning (node, next_index):
      ('op', 'and'|'or'|'not'|'atleast', [nodes], threshold)  — combinator (threshold
                                          is the N for atleast(N, ...); None otherwise)
      ('geno', rsid, a1, a2)             — exact genotype atom   rs123(A;B)
      ('allele', rsid, a)                — allele-presence atom   rs123(A)
      ('gs', id)                         — nested genoset ref     gs123
    Tolerant of whitespace/newlines and trailing commas (both occur in the mirror)."""
    n = len(s)

    def ws(j):
        while j < n and s[j] in " \t\r\n":
            j += 1
        return j

    i = ws(i)
    m = re.match(r"(and|or|not|atleast)\b", s[i:], re.I)
    if m:
        op = m.group(1).lower(); i = ws(i + m.end())
        if i >= n or s[i] != "(":
            raise ValueError("expected '(' after operator")
        i += 1
        threshold = None
        if op == "atleast":                # atleast(N, expr, expr, ...)
            i = ws(i)
            mm = re.match(r"\d+", s[i:])
            if not mm:
                raise ValueError("atleast expects a count")
            threshold = int(mm.group()); i = ws(i + mm.end())
            if i >= n or s[i] != ",":
                raise ValueError("atleast expects a comma after the count")
            i += 1
        args = []
        while True:
            i = ws(i)
            if i < n and s[i] == ")":      # end / trailing comma
                break
            node, i = _parse_criteria(s, i)
            args.append(node)
            i = ws(i)
            if i < n and s[i] == ",":
                i += 1
                continue
            break
        i = ws(i)
        if i >= n or s[i] != ")":
            raise ValueError("expected ')'")
        return ("op", op, args, threshold), i + 1
    m = _GS_ATOM.match(s[i:])
    if not m:
        raise ValueError(f"unexpected token: {s[i:i + 20]!r}")
    ident = m.group(1).lower(); i += m.end(); j = ws(i)
    if j < n and s[j] == "(":          # rs/gs atom carrying a genotype/allele
        k = s.index(")", j)
        parts = [a.strip() for a in s[j + 1:k].split(";")]
        if len(parts) > 2 or any(not re.fullmatch(r"[a-zA-Z0-9+-]+", a) for a in parts):
            raise ValueError("expected one allele or a pair separated by ';'")
        if len(parts) == 2:
            return ("geno", ident, *parts), k + 1
        return ("allele", ident, parts[0]), k + 1
    return ("gs", ident), i            # bare reference (a nested genoset)


def _allele_carried(user, allele, orientation) -> bool:
    """True iff the user's plus-strand genotype carries `allele`, normalising the
    SNPedia allele to the plus strand via StabilizedOrientation (reverse-complement
    when 'minus'; single-base only) — same convention as `genotype_calls.alleles_match`."""
    a = allele.upper()
    if orientation == "minus" and a in COMPLEMENT:
        a = COMPLEMENT[a]
    return a in [x.upper() for x in user]


def _eval_node(node, alleles, orient, gcrit, cache, stack) -> bool | None:
    """None means undetermined. Only a known mismatch can satisfy a negation."""
    kind = node[0]
    if kind == "op":
        op, args = node[1], node[2]
        if not args:
            return None
        if op == "not":
            if len(args) != 1:
                return None
            value = _eval_node(args[0], alleles, orient, gcrit, cache, stack)
            return None if value is None else not value
        vals = [_eval_node(a, alleles, orient, gcrit, cache, stack) for a in args]
        # AND and OR are threshold rules too. Unknown votes matter only if
        # they could change the result.
        threshold = {"and": len(vals), "or": 1, "atleast": node[3]}[op]
        yes = vals.count(True)
        if yes >= threshold:
            return True
        if yes + vals.count(None) < threshold:
            return False
        return None
    if kind == "geno":
        _, rsid, a1, a2 = node
        u = alleles.get(rsid)
        return genotype_calls.alleles_match(u, a1, a2, orient.get(rsid)) if u else None
    if kind == "allele":
        _, rsid, a = node
        u = alleles.get(rsid)
        return _allele_carried(u, a, orient.get(rsid)) if u else None
    if kind == "gs":
        return _gs_fires(node[1], alleles, orient, gcrit, cache, stack)
    return None


def _gs_fires(gs, alleles, orient, gcrit, cache, stack) -> bool | None:
    """Preserve unknown results through nested rules, including reference cycles."""
    if gs in cache:
        return cache[gs]
    crit = gcrit.get(gs)
    if not crit or gs in stack:
        return None
    stack.add(gs)
    try:
        node, end = _parse_criteria(crit)
        if crit[end:].strip():
            raise ValueError("unexpected text after genoset rule")
        res = _eval_node(node, alleles, orient, gcrit, cache, stack)
    except (ValueError, IndexError, RecursionError):
        res = None
    finally:
        stack.discard(gs)
    # A nested cycle can resolve once its parent is decided by another branch.
    if res is not None or not stack:
        cache[gs] = res
    return res


def genoset_findings(min_mag, max_mag, repute, keyword, genoset=None) -> list:
    """type='genoset' Findings for SNPedia genosets that FIRE against the genome —
    boolean rules (`genoset_attrs.criteria`) over the same resolved genotypes as
    SNPedia findings. Filtered by magnitude/repute and (by summary) keyword. [] when genoset_attrs
    isn't built. Content + cited PMIDs are attached later, for the paged set only.

    D47: `genoset` (an already-canonical `gs123`) evaluates that ONE rule instead of all
    of them, and an id the catalog does not carry is a loud `NotFound` rather than an
    empty page — an explicit by-id fetch that answers "nothing" for a typo is the kind of
    silence Rule 11 forbids. A rule that is in the catalog and does not fire still
    returns []: the rule exists, but is false or undetermined. The criteria map
    is NOT pruned to the one id, because a genoset's criteria may reference other
    genosets and pruning would make a nested rule silently false."""
    with closing(config.connect_ro("snpedia")) as sn:
        if not has_table(sn, "genoset_attrs"):
            if genoset:
                raise NotFound("genoset table not built", entity="genoset_attrs",
                               suggestion="run build_snpedia.py")
            return []
        rows = sn.execute("SELECT genoset,magnitude,repute,summary,criteria "
                          "FROM genoset_attrs").fetchall()
        gcrit = {r["genoset"]: r["criteria"] for r in rows if r["criteria"]}
        if genoset and genoset not in gcrit:
            known = any(r["genoset"] == genoset for r in rows)
            raise NotFound(
                f"genoset {genoset} has no criteria in this SNPedia catalog, so it "
                "cannot be evaluated" if known else
                f"genoset {genoset} is not in this SNPedia catalog",
                entity="genoset",
                suggestion="query_findings() lists the genosets that fire for this "
                           "genome, each with its id")
        if not gcrit:
            return []
        attrs = {r["genoset"]: r for r in rows}
        orient = {r["rsid"]: r["orientation"] for r in
                  sn.execute("SELECT DISTINCT rsid,orientation FROM genotype_attrs")}
    # Resolve co-located aliases and split rows exactly as for direct findings.
    rsids = {r for c in gcrit.values()
             for r in (coordinates.norm_rsid(x) for x in re.findall(r"rs\d+", c, re.I)) if r}
    alleles = {}  # rsid -> [allele, allele] (the user's plus-strand genotype)
    try:
        for rsid, v in genotype_calls.resolved_genotypes(rsids).items():
            al = gt_alleles(v["gt"], v["ref"], v["alt"])
            if al and len(al) == 2:
                alleles[rsid] = al
    except GenoscopeError:
        if genoset:
            raise      # D47: a by-id fetch must not read "no genome" as "it did not fire"
        return []
    terms = retrieval.terms(keyword)
    cache, out = {}, []
    for gs in ([genoset] if genoset else gcrit):
        if _gs_fires(gs, alleles, orient, gcrit, cache, set()) is not True:
            continue
        a = attrs[gs]
        mag = a["magnitude"]
        if min_mag is not None and (mag is None or mag < min_mag):
            continue
        if max_mag is not None and (mag is None or mag > max_mag):
            continue
        if repute and (a["repute"] or "").lower() != repute.lower():
            continue
        if terms:
            hay = (a["summary"] or "").lower()
            if not any(all(t in hay for t in item.lower().split()) for item in terms):
                continue
        out.append(Finding(type="genoset", id=gs, summary=a["summary"],
                           magnitude=mag, repute=a["repute"]))
    return out


def attach_genoset_content(genoset_findings):
    """For type='genoset' findings (the returned set): content = the genoset page
    as plain text (lists its constituent genotypes), pmids = the page's cited PMIDs."""
    if not genoset_findings:
        return
    by_title = {f"Gs{f.id[2:]}": f for f in genoset_findings}
    with closing(config.connect_ro("snpedia")) as sn:
        if not has_table(sn, "snpedia_pages"):
            return
        page_f = {}  # page_id -> finding
        tl = list(by_title)
        for i in range(0, len(tl), 900):
            ch = tl[i:i + 900]; ph = ",".join("?" * len(ch))
            for row in sn.execute("SELECT page_id,title,raw_json FROM snpedia_pages "
                                  f"WHERE title IN ({ph})", ch):
                f = by_title.get(row["title"])
                if f:
                    f.content = _wikitext_to_text(_wikitext(row["raw_json"]))
                    page_f[row["page_id"]] = f
        if page_f and has_table(sn, "snpedia_references"):
            pids = list(page_f)
            for i in range(0, len(pids), 900):
                ch = pids[i:i + 900]; ph = ",".join("?" * len(ch))
                for row in sn.execute("SELECT page_id,pmid FROM snpedia_references "
                                      f"WHERE page_id IN ({ph}) AND pmid IS NOT NULL "
                                      "AND pmid<>''", ch):
                    f = page_f.get(row["page_id"])
                    if f is not None:
                        f.pmids = (f.pmids or []) + [str(row["pmid"])]
    for f in genoset_findings:
        if f.pmids:
            f.pmids = sorted(set(f.pmids))


# ─── ancestry + ancestry-matched frequencies (ancestry-frequencies.spec) ─────
def _attach_population_freq(pairs, population):
    """Annotate snpedia findings with the user's genotype frequency in `population`
    (a superpopulation: EUR/EAS/AFR/SAS/AMR) and a frequency_flag when it's rare/
    absent there. Uses the genome's plus-strand genotype at each finding's position,
    matched to plus-strand `pop_freq`. No-ops when pop_freq is absent."""
    pop = (population or "").upper()
    if not pairs or pop not in ancestry_inference.SUPERPOPS:
        return
    with closing(config.connect_ro("snpedia")) as sn:
        if not has_table(sn, "pop_freq"):
            return
        rsids = [f.id for f, _ in pairs]
        freq = {}  # rsid -> {genotype -> af}
        for i in range(0, len(rsids), 900):
            ch = rsids[i:i + 900]; ph = ",".join("?" * len(ch))
            for r in sn.execute("SELECT rsid,genotype,freq FROM pop_freq "
                                f"WHERE population=? AND rsid IN ({ph})", [pop, *ch]):
                freq.setdefault(r["rsid"], {})[r["genotype"]] = r["freq"]
    for f, row in pairs:
        gmap = freq.get(f.id)
        g = genotype_calls.plus_genotype(row)
        if not gmap or g is None:
            continue
        f.population = pop
        af = gmap.get(g, 0.0)        # genotype present in this pop's labels? else ~0
        f.population_geno_freq = af
        if af > 0:
            f.rarity_phrase = rarity_phrase(af, pop)
        if af <= 0:
            f.frequency_flag = "absent_in_population"
        elif af < 0.01:
            f.frequency_flag = "rare_in_population"


def carried_genotypes(rsid, gene, chrom, min_mag, max_mag, repute, *, ambiguous=None,
                       population=None):
    """The SNPedia genotypes the genome carries under the gene/chrom/magnitude/repute/
    rsid filters (NOT keyword): returns (pairs, blocks, n_candidates) where `pairs` is
    [(Finding(type='snpedia'), genome_row), ...] (the genome row that matched, so callers
    can read dp/gq/filter), `blocks` the LD blocks and `n_candidates` the number of
    `genotype_attrs` candidate rows before the genome join (0 -> nothing matched the
    filters at all). Shared by `_query_findings` and `discover`."""
    with closing(config.connect_ro("snpedia")) as sn:
        has_genes = has_table(sn, "gene_lookup")
        where, params = [], []
        if rsid:
            where.append("g.rsid=?"); params.append(coordinates.norm_rsid(rsid))
        if repute:
            where.append("g.repute=?"); params.append(repute)
        if min_mag is not None:
            where.append("g.magnitude>=?"); params.append(min_mag)
        if max_mag is not None:
            where.append("g.magnitude<=?"); params.append(max_mag)
        if gene:
            if not has_genes:
                raise NotFound("gene lookup table not built", entity="gene_lookup",
                               suggestion="run build_gene_lookup.py")
            # gene_lookup stores a slash-delimited display string. Match complete
            # symbols (including hyphens) without duplicating multi-gene findings.
            where.append("instr('/' || gl.gene || '/', '/' || ? || '/') > 0")
            params.append(gene)
        # Candidates are filtered by gene/magnitude/repute/rsid but NOT keyword: the
        # keyword splits the *result* into snpedia + pmid findings below, and pmid
        # findings depend on papers cited by ALL the carried variants (a paper can
        # match while the citing variant's own annotation doesn't).
        gsel = "gl.gene" if has_genes else "NULL"
        join = " LEFT JOIN gene_lookup gl ON gl.rsid=g.rsid" if has_genes else ""
        sql = (f"SELECT g.rsid,g.allele1,g.allele2,g.magnitude,g.repute,g.summary,"
               f"g.orientation,{gsel} AS gene FROM genotype_attrs g{join}")
        if where:
            sql += " WHERE " + " AND ".join(where)
        cand = sn.execute(sql, params).fetchall()
        blocks = _load_ld_blocks(sn, population)  # for LD clumping (mcp.spec.md §7.2)
        if not cand:
            return [], blocks, 0

    calls = genotype_calls.resolved_genotypes({r["rsid"] for r in cand}, ambiguous=ambiguous)
    carried = []
    for r in cand:
        v = calls.get(r["rsid"])
        if v is None or (chrom and chrom_key(v["chrom"]) != chrom_key(chrom)):
            continue
        alleles = gt_alleles(v["gt"], v["ref"], v["alt"])
        if not genotype_calls.alleles_match(alleles, r["allele1"], r["allele2"], r["orientation"]):
            continue
        carried.append((Finding(
            type="snpedia", id=r["rsid"], variant_id=r["rsid"], gene=r["gene"],
            chrom=v["chrom"], pos=v["pos"],
            genotype=f"({r['allele1']};{r['allele2']})",
            magnitude=r["magnitude"], repute=r["repute"], summary=r["summary"]), v))
    return carried, blocks, len(cand)


def _query_findings(rsid, gene, chrom, min_mag, max_mag, repute, keyword,
                    limit, offset, order_by, clump=False,
                    include_retracted=True, population=None,
                    genoset=None) -> FindingsOut:
    ambiguous = set()
    if genoset:
        # D47: a by-id genoset fetch. The snpedia and pmid legs are about carried
        # genotypes at a site, which this query is not asking for, so they are skipped
        # rather than filtered to nothing; the genoset leg below does the work.
        pairs, blocks = [], {}
    else:
        pairs, blocks, n_candidates = carried_genotypes(
            rsid, gene, chrom, min_mag, max_mag, repute, ambiguous=ambiguous,
            population=population)
        # Whole-genome rules have their own magnitude, repute and summary.
        if not n_candidates and (rsid or gene or chrom):
            return FindingsOut(total_matches=0, findings=[])
    carried = []  # every type='snpedia' finding under the filters, with its call quality
    for f, row in pairs:
        dp, gq, filt = row["dp"], row["gq"], row["filter"]
        f.call = CallQuality(dp=dp, gq=gq, filter=filt,
                             low_confidence=call_quality.low_confidence(dp, gq, filt))
        carried.append(f)
    # A genoset query carries no genotypes to split, so the keyword legs (the snpedia
    # page index and the cited abstracts) have nothing to read; `keyword` still filters
    # the genoset's own summary, inside `genoset_findings`.
    kw_terms = bool(retrieval.terms(keyword)) and not genoset
    kw_snpedia = None
    if kw_terms:
        with closing(config.connect_ro("snpedia")) as sn:
            kw_snpedia = _snpedia_keyword_rsids(sn, keyword)

    # Keyword splits the result: snpedia findings whose own annotation matches, PLUS
    # pmid findings for cited papers whose abstract/title matches (both returned).
    retracted_excluded = 0
    if kw_terms:
        results = [f for f in carried if f.id in kw_snpedia]
        pmid_findings, retracted_excluded = _pmid_findings(
            carried, keyword, include_retracted)
        results += pmid_findings
    else:
        results = carried

    # Genosets: SNPedia boolean rules over multiple genotypes that fire as their own
    # type='genoset' findings. They span several variants, so they're included only
    # for whole-genome queries (no single-variant rsid/gene/chrom filter) — or, with
    # `genoset`, as the one rule the caller named (D47).
    if genoset or not (rsid or gene or chrom):
        results = results + genoset_findings(min_mag, max_mag, repute, keyword, genoset)

    snp = [f for f in results if f.type == "snpedia"]
    warning = assign_clumps(snp, blocks, population)
    clumped = clump and (bool(genoset) or any(f.clump_id is not None for f in snp))
    if clumped:
        results = _collapse_clumps(snp) + [f for f in results if f.type != "snpedia"]

    total = len(results)
    results.sort(key=_ORDER[order_by])
    returned = results[offset:offset + limit]  # stable page (id tiebreaker, above)
    # content (full wikitext) + cited pmids for the returned snpedia findings; pmid
    # findings already carry content (the abstract); genosets get the genoset page.
    _attach_content_and_pmids([f for f in returned if f.type == "snpedia"])
    attach_genoset_content([f for f in returned if f.type == "genoset"])
    if population:  # ancestry-matched genotype frequency + rarity flag (snpedia only)
        # Keep the exact matched row through sorting, clumping and pagination.
        page = {id(f) for f in returned if f.type == "snpedia"}
        _attach_population_freq([(f, row) for f, row in pairs if id(f) in page], population)
    out = FindingsOut(total_matches=total, findings=returned, clumped=clumped,
                      retracted_excluded=retracted_excluded,
                      next=_findings_next(returned, rsid, gene, chrom, keyword,
                                          population, genoset))
    if rsid and ambiguous:
        out.suggestion = ("No unambiguous diploid genotype could be resolved for this "
                          "site. Inspect its raw calls with query_variant.")
    elif warning and (not blocks or population or clump):
        out.suggestion = warning
    # A bare rsID query is an exact by-id fetch (the by-id retrieval Finding.by_id_hint
    # names): the caller asked for that one variant's findings in full, so it's the
    # uncapped escape hatch — never trimmed by the response-size cap, even when a
    # single finding's wikitext overflows the budget. A `genoset` query is the same kind
    # of fetch over a genoset page: a caller who names one rule asked for its source text,
    # so it must arrive whole rather than shed (D47).
    if (rsid or genoset) and not retrieval.terms(keyword):
        out._cap_exempt = True
    return out


def _pmids_in_corpus(pmids) -> set:
    """The subset of `pmids` present in the pubmed `articles` table (chunked by 900).
    Empty when there is no corpus or the check fails."""
    def check():
        want = sorted({str(p) for p in pmids})
        found = set()
        with retrieval.pubmed() as pm:
            for i in range(0, len(want), 900):
                ch = want[i:i + 900]
                ph = ",".join("?" * len(ch))
                found |= {str(r[0]) for r in pm.execute(
                    f"SELECT pmid FROM articles WHERE pmid IN ({ph})", ch)}
        return found
    return availability.hint("articles", check) or set()


def _findings_next(returned, rsid, gene, chrom, keyword, population,
                   genoset=None) -> list[str]:
    """First-item-only rules, so the strings are stable when the response cap sheds
    trailing findings. An empty page gives []."""
    if not returned:
        return []
    first, nxt = returned[0], []
    if not population and first.type == "snpedia" and availability.has_pop_freq():
        nxt.append("infer_ancestry()")
    if first.pmids:
        present = _pmids_in_corpus(first.pmids)
        p = next((str(p) for p in first.pmids if str(p) in present), None)
        if p:
            nxt.append(f"search_literature(pmid={p!r})")
    # `discover()` is offered to a whole-genome query only, and a `genoset` query is as
    # narrow as a by-rsID one (D47).
    if (not (rsid or gene or chrom or genoset or retrieval.terms(keyword))
            and availability.has_genotype_attrs()):
        nxt.append("discover()")
    return nxt[:3]


# ── plain-text converter for SNPedia / genoset page content (spec 2.2) ──────
_SENT_OPEN, _SENT_CLOSE = "", ""      # opaque-text placeholders
_CLNSIG_WORDS = {"0": "uncertain significance", "1": "not provided", "2": "benign",
                 "3": "likely benign", "4": "likely pathogenic", "5": "pathogenic",
                 "6": "drug response", "7": "histocompatibility", "255": "other"}
_LINK_DROP = ("file:", "image:", "category:")
_EXT_LINK = re.compile(r"\[(https?://[^\s\]]+)(?:\s+([^\]]*))?\]")


def _match_close(text, i, opener, closer):
    """Index just past the closer matching the opener at text[i], depth-counted; None
    when unbalanced (the caller then treats the opener as literal text)."""
    depth, j, n = 0, i, len(text)
    while j < n:
        if text.startswith(opener, j):
            depth += 1; j += len(opener)
        elif text.startswith(closer, j):
            depth -= 1; j += len(closer)
            if depth == 0:
                return j
        else:
            j += 1
    return None


def _replace_templates(text, fn) -> str:
    """Replace each balanced `{{...}}` by fn(body); an unbalanced `{{` stays literal."""
    out, i, n = [], 0, len(text)
    while i < n:
        if text.startswith("{{", i):
            end = _match_close(text, i, "{{", "}}")
            if end is not None:
                out.append(fn(text[i + 2:end - 2]))
                i = end
                continue
            out.append("{{"); i += 2
            continue
        out.append(text[i]); i += 1
    return "".join(out)


def _links(text) -> str:
    """Rule 4: `[[target|label]]` -> label, `[[target]]` -> target, File/Image/Category
    links dropped, external links to their label (or URL). Unbalanced `[[` stays literal."""
    out, i, n = [], 0, len(text)
    while i < n:
        if text.startswith("[[", i):
            end = _match_close(text, i, "[[", "]]")
            if end is None:
                out.append("[["); i += 2
                continue
            inner = text[i + 2:end - 2]
            if not inner.strip().lower().startswith(_LINK_DROP):
                target, _, label = inner.partition("|")
                out.append(_links(label.strip() or target.strip()))
            i = end
            continue
        out.append(text[i]); i += 1
    return _EXT_LINK.sub(lambda m: (m.group(2) or m.group(1)).strip(), "".join(out))


def _split_template(body) -> list[str]:
    """Split a template body on top-level `|` (nesting-aware for `{{ }}` and `[[ ]]`)."""
    parts, cur, depth, i, n = [], [], 0, 0, len(body)
    while i < n:
        two = body[i:i + 2]
        if two in ("{{", "[["):
            depth += 1; cur.append(two); i += 2
        elif two in ("}}", "]]"):
            depth = max(0, depth - 1); cur.append(two); i += 2
        elif body[i] == "|" and depth == 0:
            parts.append("".join(cur)); cur = []; i += 1
        else:
            cur.append(body[i]); i += 1
    parts.append("".join(cur))
    return parts


def _clean_arg(value) -> str:
    """A template argument value as plain text: nested templates dropped, links per
    rule 4, quote marks removed, whitespace collapsed. 'None' counts as empty."""
    v = _links(_replace_templates(value, lambda _b: ""))
    v = re.sub(r"'''|''", "", v)
    v = " ".join(v.split())
    return "" if v.lower() == "none" else v


def _parse_args(parts, continuation=False):
    """(named, positional) from split args. Named keys lower-cased and trimmed, split at
    the first `=` (only when the key part holds no markup). With `continuation`
    (ClinVar), a positional argument after a named one is re-joined to it with `|`."""
    named, pos, last = {}, [], None
    for p in parts:
        k, eq, v = p.partition("=")
        if eq and "{{" not in k and "[[" not in k and k.strip():
            last = " ".join(k.lower().split())
            named.setdefault(last, v)
        elif continuation and last is not None:
            named[last] += "|" + p
        elif not continuation:
            pos.append(p)
    return ({k: _clean_arg(v) for k, v in named.items()},
            [_clean_arg(p) for p in pos])


def _digits(v) -> str:
    m = re.search(r"\d+", v or "")
    return m.group(0) if m else ""


def _seg_line(head, segs, n, no_n_head) -> str:
    """`<head> (PMID n): s1; s2` / `<head> (PMID n)` / `<no_n_head>: s1; s2`; '' if empty."""
    segs = [s for s in segs if s]
    if n:
        return f"{head} (PMID {n})" + (": " + "; ".join(segs) if segs else "")
    return f"{no_n_head}: " + "; ".join(segs) if segs else ""


def _vals(raw) -> list[str]:
    """`|`-joined ClinVar value parts: empty and not_provided dropped, deduplicated."""
    out = []
    for p in (raw or "").split("|"):
        p = p.strip()
        if p and p.lower().replace("_", " ") != "not provided" and p not in out:
            out.append(p)
    return out


def _clinvar_line(a) -> str:
    sig = "/".join(_CLNSIG_WORDS.get(p.strip(), p.strip())
                   for p in a.get("clnsig", "").split("|") if p.strip())
    cond = ", ".join(_vals(a.get("clndbn") or a.get("disease")))
    rev = ", ".join(_vals(a.get("clnrevstat")))
    acc = ", ".join(_vals(a.get("clnacc")))
    if not sig and not cond:
        return ""
    fwd = a.get("reversed", "").strip().lower() in ("true", "yes", "1")
    allele = (a.get("fwdalt") if fwd else a.get("alt")) or ""
    head = f"ClinVar (SNPedia snapshot, allele {allele})" if allele else \
        "ClinVar (SNPedia snapshot)"
    body = (f"{sig} for {cond}" if sig and cond else sig or f"condition: {cond}")
    return f"{head}: {body}" + (f"; review: {rev}" if rev else "") + \
        (f"; {acc}" if acc else "")


def _render_template(body):
    """(text, is_block) for an allow-listed template, else None (dropped, never raw)."""
    parts = _split_template(body)
    name = " ".join(parts[0].strip().lower().split())
    if name.startswith(":"):                       # transclusion `{{:ClinGen Actionability X}}`
        name, parts = name[1:].strip(), [parts[0].strip()[1:]]
    if name == "include":                          # `{{Include|ClinGen Actionability X}}`
        named, pos = _parse_args(parts[1:])
        if not pos:
            return None
        name, parts = " ".join(pos[0].lower().split()), [pos[0]]
    if name.startswith("clingen actionability"):
        rest = " ".join(parts[0].split())[len("clingen actionability"):].strip()
        return ("ClinGen actionability list" + (f": {rest}" if rest else ""), True)
    if name == "clinvar":
        named, _ = _parse_args(parts[1:], continuation=True)
        line = _clinvar_line(named)
        return (line, True) if line else None
    named, pos = _parse_args(parts[1:])
    first = named.get("pmid") or (pos[0] if pos else "")
    if name == "pmid auto":
        n = _digits(first)
        t = named.get("title", "")
        return (f"PMID {n}" + (f": {t}" if t else ""), True) if n else None
    if name == "pmid":
        n = _digits(first)
        return (f"PMID {n}", False) if n else None
    if name == "pmid auto gwas":
        segs = [named.get("trait", ""),
                f"p={named['pval']}" if named.get("pval") else "",
                f"OR {named['or']}" if named.get("or") else "",
                f"risk allele {named['riskallele']}" if named.get("riskallele") else ""]
        line = _seg_line("GWAS", segs, _digits(named.get("pmid")), "GWAS")
        return (line, True) if line else None
    if name == "gwas summary":
        segs = [named.get("condition", ""),
                f"p={named['pvalue']}" if named.get("pvalue") else "",
                f"OR {named['or']}" if named.get("or") else "",
                f"95% CI {named['95ci']}" if named.get("95ci") else "",
                f"risk allele {named['risk allele']}" if named.get("risk allele") else ""]
        line = _seg_line("GWAS summary", segs, _digits(named.get("pubmedid")),
                         "GWAS summary")
        return (line, True) if line else None
    if name == "report ge":
        segs = [named.get("disease", ""),
                f"OR {named['oddsratioall']}" if named.get("oddsratioall") else "",
                f"risk allele {named['riskallele']}" if named.get("riskallele") else "",
                f"population {named['riskpopulation']}"
                if named.get("riskpopulation") else ""]
        line = _seg_line("Association report", segs, _digits(named.get("pubmed")),
                         "Association report")
        return (line, True) if line else None
    if name == "omim":
        oid = named.get("omim") or named.get("id") or (pos[0] if pos else "")
        if not oid:
            return None
        d = named.get("desc", "")
        return (f"OMIM {oid}" + (f": {d}" if d else ""), True)
    if name == "doi":
        v = named.get("doi") or (pos[0] if pos else "")
        return (f"doi:{v}", False) if v else None
    if name == "hgsnp":
        segs = [f"{lab} {named[k]}" for k, lab in (
            ("derived_haplogroup", "derived haplogroup"),
            ("ancestral_allele", "ancestral allele"),
            ("derived_allele", "derived allele")) if named.get(k)]
        return ("Haplogroup SNP: " + "; ".join(segs), True) if segs else None
    if name == "haplogroup":
        return (f"haplogroup {pos[0]}", False) if pos and pos[0] else None
    return None            # Rsnum, Genotype, on chip, population diversity, Genoset,
    #                        #show:, and every unrecognised name


_LIST_RUN = re.compile(r"^[*#;:]+")
_HEADING = re.compile(r"^(={1,5})\s*(.*?)\s*\1\s*$")


def _line_text(line) -> str:
    """Rule 5 for one line (line-start constructs only)."""
    m = _HEADING.match(line.strip())
    if m:
        return f"{m.group(2)}:" if m.group(2) else ""
    run = _LIST_RUN.match(line)
    if not run:
        return line
    rest = line[run.end():].strip()
    chars = run.group(0)
    if "*" in chars or "#" in chars:
        return f"- {rest}" if rest else ""
    if chars[0] == ":":
        return rest
    term, sep, definition = rest.partition(" : ")      # `;` definition
    return f"{term.strip()}: {definition.strip()}" if sep else (
        f"{rest}:" if rest else "")


def _wikitext_to_text(wikitext) -> str | None:
    """SNPedia / genoset page wikitext -> plain text (spec 2.2). Pure, deterministic and
    total: scanners with explicit depth counters, an unbalanced opener stays literal,
    unknown templates are dropped (never rendered raw). None when nothing is left."""
    if not wikitext:
        return None
    text = str(wikitext).replace(_SENT_OPEN, "").replace(_SENT_CLOSE, "")
    m = re.match(r"\s*#redirect\s*\[\[([^\]|]*)", text, re.IGNORECASE)
    if m:                                                           # rule 0
        return f"Redirect: {m.group(1).strip()}"
    text = re.sub(r"<!--.*?-->", "", text, flags=re.DOTALL)         # rule 1
    text = re.sub(r"<ref\b[^>]*/>|<ref\b[^>]*>.*?</ref\s*>", "", text,
                  flags=re.DOTALL | re.IGNORECASE)
    text = re.sub(r"<(nowiki|gallery)\b[^>]*/>|<(nowiki|gallery)\b[^>]*>.*?</\2\s*>",
                  "", text, flags=re.DOTALL | re.IGNORECASE)
    text = re.sub(r"__[A-Z]+__", "", text)
    pieces: list[tuple[str, bool]] = []

    def tpl(body):                                                  # rule 2
        r = _render_template(body)
        if r is None or not r[0]:
            return ""
        pieces.append(r)
        return f"{_SENT_OPEN}{len(pieces) - 1}{_SENT_CLOSE}"
    text = _replace_templates(text, tpl)
    text = re.sub(r"(?m)^\{\|.*?^\|\}[ \t]*$", "", text, flags=re.DOTALL)   # rule 3
    text = _links(text)                                             # rule 4
    text = "\n".join(_line_text(ln) for ln in text.split("\n"))     # rule 5
    text = re.sub(r"'''|''", "", text)
    text = re.sub(r"<br\s*/?>", "\n", text, flags=re.IGNORECASE)
    text = re.sub(r"</?[A-Za-z][^>]*>", "", text)

    def put(mm):
        t, block = pieces[int(mm.group(1))]
        return f"\n{t}\n" if block else t
    text = re.sub(f"{_SENT_OPEN}(\\d+){_SENT_CLOSE}", put, text)
    lines = (" ".join(ln.split()) for ln in text.split("\n"))        # rule 6
    text = "\n".join(ln for ln in lines if ln != "-")  # marker left by a block-only item
    text = re.sub(r"\n{3,}", "\n\n", text).strip()
    return text or None
