#!/usr/bin/env python3
"""Look up PubMed IDs (PMIDs) for a list of dbSNP rsIDs.

Reads rsIDs from stdin (one per line) or from a result.sqlite produced by the
annotation app (--from-sqlite), then for each rsID collects PMIDs, labelling
where each came from:

  dbsnp   — curated citations, via E-utilities elink (dbfrom=snp, db=pubmed)
  litvar  — text-mined mentions, via the LitVar2 API
  snpedia — curated wiki citations, via a local join (--snpedia-db)

NCBI queries use dbsnp and/or litvar (--source). For whole-genome scale, prefer
the local indexes instead: --local-db (LitVar, build_litvar.py) and/or
--snpedia-db (SNPedia, build_snpedia.py) resolve by local join — instant, no
network, no cap — and can be combined.

With --from-sqlite, --loci-db (a DB carrying snpedia_loci, e.g. data/snpedia.db)
adds the canonical rsIDs the genome carries at a SNPedia locus but keys under a
different, co-located/merged rsID — so their literature isn't dropped (the
rsID-keyed read alone misses them; ACTN3 rs1815739 vs the genome's rs1857733425).

Output is TSV: rsid<TAB>pmid<TAB>source, one row per (rsid, pmid); a PMID found by
several sources is emitted once with the sources ';'-joined. rsIDs with no PMIDs
appear once with empty pmid/source. Stdlib only.

NCBI etiquette: set NCBI_EMAIL and (optionally) NCBI_API_KEY in the environment,
or pass --email / --api-key, to identify yourself and raise the rate limit.
"""

from __future__ import annotations

import argparse
import os
import re
import sqlite3
import sys
import urllib.error
import urllib.parse
from typing import TextIO

import ncbi_eutils as ncbi
from mcp_server.artifacts import Counts
from mcp_server.variant_identity import matched_ids
from mcp_server.coverage import chrom_aliases

LITVAR = "https://www.ncbi.nlm.nih.gov/research/litvar2-api"
USER_AGENT = "rsid_to_pmid/1.0 (+https://github.com/; stdlib urllib)"

# rsIDs per elink request. Kept SMALL on purpose: a snp->pubmed elink for many
# heavily-cited SNPs returns a very large link set, so big batches make NCBI drop
# the connection mid-response (IncompleteRead) and trip rate limits faster. A
# failed chunk is bisected (see query_dbsnp), so this is just the starting size.
ELINK_BATCH = 20
# Give up after this many consecutive single-rsID elink failures — at that point
# NCBI is almost certainly blocking us and bisecting further only makes it worse.
ELINK_ABORT_AFTER = 8
LITVAR_INTERVAL = 0.34     # LitVar2 ~3 req/s
RSID_RE = re.compile(r"^rs(\d+)$", re.IGNORECASE)
SPLIT_RE = re.compile(r"[;,\s]+")


# ─── Input ────────────────────────────────────────────────────────────────
def read_rsids_stdin() -> list[str]:
    return sys.stdin.read().splitlines()


def read_rsids_sqlite(path: str) -> list[str]:
    """Distinct verified catalog IDs from a result.sqlite, including aliases."""
    conn = sqlite3.connect(f"file:{urllib.parse.quote(path)}?mode=ro", uri=True)
    try:
        rows = conn.execute(
            f"SELECT DISTINCT rsid FROM ({matched_ids(conn)})"
        ).fetchall()
    finally:
        conn.close()
    return [r[0] for r in rows]


def colocated_rsids(genome_path: str, loci_db_path: str) -> list[str]:
    """Canonical SNPedia rsIDs the genome carries (GRCh37 position + alleles) but
    keys under a DIFFERENT rsID — co-located dbSNP records or merges. The harvest is
    rsID-keyed, so it silently skips these and drops their literature: e.g. ACTN3
    rs1815739 when the genome is keyed the co-located rs1857733425 at the same site.
    Resolve them via `snpedia_loci` (in `loci_db_path`, e.g. data/snpedia.db) so
    their PMIDs are pulled in too. Allele-aware — same REF, overlapping ALT —
    mirroring query_variant's fallback, so an allele-incompatible co-located record
    (e.g. an INDEL sharing the site) is NOT pulled. [] if snpedia_loci is absent."""
    conn = sqlite3.connect(f"file:{urllib.parse.quote(genome_path)}?mode=ro", uri=True)
    try:
        conn.execute("ATTACH DATABASE ? AS loci", (loci_db_path,))
        if not conn.execute("SELECT 1 FROM loci.sqlite_master WHERE type='table' "
                            "AND name='snpedia_loci'").fetchone():
            return []
        # Expand only the catalog's distinct chromosome labels. Keep v.chrom
        # and v.pos bare so each alias can use the genome's (chrom,pos) index.
        labels = conn.execute("SELECT DISTINCT chrom FROM loci.snpedia_loci "
                              "WHERE chrom IS NOT NULL").fetchall()
        conn.execute("CREATE TEMP TABLE chrom_names (label TEXT, alias TEXT, "
                     "PRIMARY KEY(label, alias)) WITHOUT ROWID")
        conn.executemany("INSERT INTO chrom_names VALUES (?,?)",
                         ((name, alias) for (name,) in labels
                          for alias in {name, *chrom_aliases(name)}))
        rows = conn.execute(
            "SELECT DISTINCT sl.rsid FROM loci.snpedia_loci sl "
            "WHERE EXISTS (SELECT 1 FROM chrom_names n JOIN variants v ON v.chrom=n.alias "
            "  WHERE n.label=sl.chrom "
            "  AND v.pos=sl.pos AND v.ref=sl.ref "
            "  AND instr(','||sl.alt||',', ','||v.alt||',')>0) "
            f"AND NOT EXISTS (SELECT 1 FROM ({matched_ids(conn)}) m WHERE m.rsid=sl.rsid)"
        ).fetchall()
        return [r[0] for r in rows]
    finally:
        conn.close()


def normalize(raw_tokens: list[str]) -> tuple[list[str], int]:
    """Parse tokens into canonical rsIDs (rs<n>), deduped in first-seen order.

    A token may hold several ids (VCF IDs can be ';'-joined). Returns
    (rsids, skipped_count); unparseable tokens are skipped."""
    seen: set[str] = set()
    out: list[str] = []
    skipped = 0
    for raw in raw_tokens:
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        for tok in SPLIT_RE.split(line):
            if not tok:
                continue
            m = RSID_RE.match(tok)
            if not m:
                skipped += 1
                print(f"WARNING: skipping unparseable token: {tok!r}",
                      file=sys.stderr)
                continue
            canon = f"rs{int(m.group(1))}"
            if canon not in seen:
                seen.add(canon)
                out.append(canon)
    return out, skipped


# ─── dbSNP citations via elink ────────────────────────────────────────────
def _fetch_elink_batch(nums: list[str], params: dict[str, str], min_interval: float,
                       num_to_rsid: dict[str, str],
                       results: dict[str, set[str]]) -> bool:
    """Fetch one elink batch (numeric SNP ids), populating results. Returns True
    on success (response parsed) or False if the request failed after retries."""
    query = ([("dbfrom", "snp"), ("db", "pubmed"), ("retmode", "json")]
             + [("id", n) for n in nums] + list(params.items()))
    url = f"{ncbi.EUTILS}/elink.fcgi?" + urllib.parse.urlencode(query)
    try:
        data = ncbi.get_json(url, user_agent=USER_AGENT, min_interval=min_interval)
    except Exception:  # noqa: BLE001 — caller decides whether to bisect/abort
        return False
    if data.get("error"):
        return False
    # Do not keep links from a failed response when retrying smaller batches.
    batch: dict[str, set[str]] = {}
    for linkset in data.get("linksets", []):
        ls_ids = linkset.get("ids") or []
        if len(ls_ids) != 1 or linkset.get("error"):
            return False
        key = str(ls_ids[0])
        if key not in nums or key in batch:
            return False
        batch[key] = set()
        for ldb in linkset.get("linksetdbs", []):
            if str(ldb.get("linkname", "")).startswith("snp_pubmed"):
                if not isinstance(ldb.get("links"), list):
                    return False
                batch[key].update(str(pmid) for pmid in ldb["links"])
    if batch.keys() != set(nums):
        return False
    for key, pmids in batch.items():
        results[num_to_rsid[key]].update(pmids)
    return True


def query_dbsnp(rsids: list[str], params: dict[str, str], min_interval: float,
                results: dict[str, set[str]]) -> list[str]:
    """Populate results[rsid] with PMIDs from elink (snp -> pubmed).

    rsIDs are fetched in chunks of ELINK_BATCH. A chunk that fails after the HTTP
    layer's retries is **bisected** and re-fetched recursively, so one oversized
    or flaky response can't drop a whole batch — only an rsID that fails on its
    own counts as failed. A circuit breaker aborts the rest after
    ELINK_ABORT_AFTER consecutive single-rsID failures (NCBI is likely blocking;
    bisecting further would only hammer it). Returns the rsIDs not covered by any
    successful response."""
    num_to_rsid = {rsid[2:]: rsid for rsid in rsids}
    done: set[str] = set()
    state = {"consec": 0, "aborted": False}

    def fetch(nums: list[str]) -> None:
        if state["aborted"] or not nums:
            return
        if _fetch_elink_batch(nums, params, min_interval, num_to_rsid, results):
            done.update(num_to_rsid[n] for n in nums)
            state["consec"] = 0
            return
        if len(nums) == 1:
            print(f"WARNING: elink failed for {num_to_rsid[nums[0]]} (after retries)",
                  file=sys.stderr)
            state["consec"] += 1
            if state["consec"] >= ELINK_ABORT_AFTER:
                state["aborted"] = True
                print("WARNING: too many consecutive elink failures — aborting "
                      "dbSNP lookups (NCBI may be rate-limiting/blocking this IP)",
                      file=sys.stderr)
            return
        mid = len(nums) // 2
        print(f"WARNING: elink batch of {len(nums)} failed; bisecting",
              file=sys.stderr)
        fetch(nums[:mid])
        fetch(nums[mid:])

    nums = list(num_to_rsid)
    for i in range(0, len(nums), ELINK_BATCH):
        if state["aborted"]:
            break
        fetch(nums[i:i + ELINK_BATCH])
    return [rsid for rsid in rsids if rsid not in done]


# ─── Local rsID -> PMID join (prebuilt index) ─────────────────────────────
def query_local(rsids: list[str], db_path: str) -> dict[str, set[str]]:
    """Resolve rsID -> {PMID} from a prebuilt rsid2pmid SQLite (build_litvar.py
    or build_snpedia.py — both share the rsid2pmid(rsid,pmid) schema). Pure local
    join — no network, so it scales to whole-genome rsID counts."""
    out: dict[str, set[str]] = {rsid: set() for rsid in rsids}
    conn = sqlite3.connect(f"file:{urllib.parse.quote(db_path)}?mode=ro", uri=True)
    try:
        cur = conn.cursor()
        for i in range(0, len(rsids), 900):  # stay under SQLite's variable limit
            chunk = rsids[i:i + 900]
            ph = ",".join("?" * len(chunk))
            for rsid, pmid in cur.execute(
                    f"SELECT rsid, pmid FROM rsid2pmid WHERE rsid IN ({ph})", chunk):
                out[rsid].add(str(pmid))
    finally:
        conn.close()
    return out


# ─── LitVar2 text-mined PMIDs ─────────────────────────────────────────────
def query_litvar(rsid: str, min_interval: float) -> set[str]:
    """PMIDs LitVar2 associates with an rsID. Best-effort: 404 (variant not in
    LitVar) and 400 (rsID LitVar rejects, e.g. an out-of-range number) both mean
    "no LitVar publications" and yield an empty set; other errors propagate."""
    varid = urllib.parse.quote(f"litvar@{rsid}##", safe="")
    url = f"{LITVAR}/variant/get/{varid}/publications"
    try:
        data = ncbi.get_json(url, user_agent=USER_AGENT, min_interval=min_interval)
    except urllib.error.HTTPError as e:
        if e.code in (400, 404):
            return set()
        raise
    return {str(p) for p in data["pmids"]}


# ─── Orchestration ────────────────────────────────────────────────────────
def run(rsids: list[str], sources: set[str], params: dict[str, str],
        eutils_interval: float) -> tuple[dict[str, set[str]], dict[str, set[str]],
                                          set[str], set[str]]:
    """Run the selected queries.

    Returns (dbsnp_hits, litvar_hits, dbsnp_failed, litvar_failed). The two
    *_failed sets hold rsIDs whose query against that source failed after
    retries — tracked per source so the caller can tell a single-source outage
    (other source still has data) from a genuine total failure."""
    dbsnp: dict[str, set[str]] = {rsid: set() for rsid in rsids}
    litvar: dict[str, set[str]] = {rsid: set() for rsid in rsids}
    dbsnp_failed: set[str] = set()
    litvar_failed: set[str] = set()

    if "dbsnp" in sources:
        dbsnp_failed.update(
            query_dbsnp(rsids, params, eutils_interval, dbsnp))

    if "litvar" in sources:
        for rsid in rsids:
            try:
                litvar[rsid] = query_litvar(rsid, LITVAR_INTERVAL)
            except Exception as e:  # noqa: BLE001 — warn + continue
                print(f"WARNING: LitVar lookup failed for {rsid}: {e}",
                      file=sys.stderr)
                litvar_failed.add(rsid)

    return dbsnp, litvar, dbsnp_failed, litvar_failed


def write_tsv(out: TextIO, rsids: list[str],
              hits_by_source: dict[str, dict[str, set[str]]]
              ) -> tuple[int, dict[str, int]]:
    """Write rsid/pmid/source rows from an ordered {source: {rsid: {pmid}}} map.

    One row per (rsid, pmid); a PMID found by several sources is emitted once
    with the sources ';'-joined (e.g. `litvar;snpedia`) — so the union is
    deduplicated here, not downstream. rsIDs with no PMID get one empty row.
    Returns (pmid_rows, {source: total_links})."""
    out.write("rsid\tpmid\tsource\n")
    sources = list(hits_by_source)
    totals = {s: 0 for s in sources}
    pmid_rows = 0
    for rsid in rsids:
        per = {s: hits_by_source[s].get(rsid, set()) for s in sources}
        for s in sources:
            totals[s] += len(per[s])
        all_pmids: set[str] = set().union(*per.values()) if per else set()
        if not all_pmids:
            out.write(f"{rsid}\t\t\n")
            continue
        for pmid in sorted(all_pmids, key=int):
            src = ";".join(s for s in sources if pmid in per[s])
            out.write(f"{rsid}\t{pmid}\t{src}\n")
            pmid_rows += 1
    return pmid_rows, totals


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Look up PubMed IDs for dbSNP rsIDs (dbSNP citations + LitVar2).")
    ap.add_argument("--from-sqlite", metavar="PATH",
                    help="read distinct rsids from a result.sqlite variants table "
                         "instead of stdin")
    ap.add_argument("--loci-db", metavar="PATH",
                    help="with --from-sqlite: also query co-located canonical rsIDs "
                         "the genome carries at a SNPedia locus but keys under a "
                         "different rsID (reads snpedia_loci from this DB, e.g. "
                         "data/snpedia.db) — recovers ACTN3-style co-located/merged "
                         "rsID literature the rsID-keyed harvest would drop")
    ap.add_argument("--source", choices=("dbsnp", "litvar", "both"), default="both",
                    help="which source(s) to query (default: both)")
    ap.add_argument("--local-db", metavar="PATH",
                    help="resolve rsID->PMID by a LOCAL join against a prebuilt "
                         "LitVar index (build_litvar.py) instead of querying NCBI — "
                         "instant, no rate limit, no cap. Bypasses --source.")
    ap.add_argument("--snpedia-db", metavar="PATH",
                    help="also union in curated PMIDs from a prebuilt SNPedia index "
                         "(build_snpedia.py), local join. Combinable with --local-db; "
                         "either local source bypasses --source/NCBI.")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                    help="contact email for NCBI E-utilities (or $NCBI_EMAIL)")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                    help="NCBI API key for a higher rate limit (or $NCBI_API_KEY)")
    ap.add_argument("-o", "--output", metavar="PATH",
                    help="write TSV here instead of stdout")
    ap.add_argument("--report", metavar="PATH", help="write JSON item counts for the upload worker")
    args = ap.parse_args(argv)

    # Read + normalize rsIDs.
    try:
        raw = (read_rsids_sqlite(args.from_sqlite) if args.from_sqlite
               else read_rsids_stdin())
    except (sqlite3.Error, OSError) as e:
        print(f"ERROR: could not read rsIDs: {e}", file=sys.stderr)
        return 2
    rsids, skipped = normalize(raw)
    # Position-aware expansion: add canonical SNPedia rsIDs the genome carries at a
    # locus but keys under a different (co-located/merged) rsID, which the rsID-keyed
    # read above misses (ACTN3-style). Their PMIDs then flow through either mode.
    if args.from_sqlite and args.loci_db:
        try:
            extra = colocated_rsids(args.from_sqlite, args.loci_db)
        except sqlite3.Error as e:
            print(f"WARNING: co-located rsID expansion failed: {e}", file=sys.stderr)
            if args.report:
                return 1
            extra = []
        seen = set(rsids)
        added = [r for r in extra if r not in seen]
        rsids.extend(added)
        print(f"Position-aware: +{len(added)} co-located canonical rsID(s) "
              f"from snpedia_loci.", file=sys.stderr)

    # A genome without any stored IDs can still have catalog matches by locus.
    if not rsids:
        Counts(0, 0, 0, 0).write(args.report)
        print("ERROR: no valid rsIDs to query "
              f"({skipped} unparseable token(s)).", file=sys.stderr)
        return 2

    # Preserve the denominator if this child dies before the final report.
    Counts(len(rsids), 0, 0, len(rsids)).write(args.report)

    # Local-join mode: resolve against prebuilt index(es), no NCBI calls. LitVar
    # (text-mined) and SNPedia (curated) can be combined; write_tsv unions and
    # dedups them, tagging each PMID with the source(s) it came from.
    if args.local_db or args.snpedia_db:
        hits: dict[str, dict[str, set[str]]] = {}
        if args.local_db:
            hits["litvar"] = query_local(rsids, args.local_db)
        if args.snpedia_db:
            hits["snpedia"] = query_local(rsids, args.snpedia_db)
        out_fh = open(args.output, "w") if args.output else sys.stdout
        try:
            rows, totals = write_tsv(out_fh, rsids, hits)
        finally:
            if args.output:
                out_fh.close()
        with_hits = sum(1 for r in rsids if any(h.get(r) for h in hits.values()))
        Counts(len(rsids), with_hits, len(rsids) - with_hits, 0).write(args.report)
        tot_str = ", ".join(f"{s} links={n}" for s, n in totals.items())
        print(f"Done (local): {rows} pmid row(s) across {with_hits}/{len(rsids)} "
              f"rsID(s) ({tot_str}) — no NCBI calls.", file=sys.stderr)
        return 0

    sources = {"dbsnp", "litvar"} if args.source == "both" else {args.source}

    params = ncbi.etiquette_params("rsid_to_pmid", args.email, args.api_key)
    eutils_interval = ncbi.rate_interval(args.api_key)

    print(f"Querying {len(rsids)} rsID(s) from {sorted(sources)} ...",
          file=sys.stderr)
    try:
        dbsnp, litvar, dbsnp_failed, litvar_failed = run(
            rsids, sources, params, eutils_interval)
    except Exception as e:  # noqa: BLE001 — unexpected fatal error
        print(f"ERROR: query failed: {e}", file=sys.stderr)
        return 1

    # Write output.
    hits = {"dbsnp": dbsnp, "litvar": litvar}
    if args.output:
        with open(args.output, "w") as fh:
            rows, totals = write_tsv(fh, rsids, hits)
    else:
        rows, totals = write_tsv(sys.stdout, rsids, hits)
    d_tot, l_tot = totals["dbsnp"], totals["litvar"]

    # An rsID "fully failed" only if every *selected* source failed for it — a
    # single-source outage (e.g. LitVar down while dbSNP succeeds) is not fatal.
    def fully_failed(r: str) -> bool:
        return (("dbsnp" not in sources or r in dbsnp_failed)
                and ("litvar" not in sources or r in litvar_failed))

    any_failed = dbsnp_failed | litvar_failed
    completed = sum(1 for r in rsids if r not in any_failed and (dbsnp[r] or litvar[r]))
    Counts(len(rsids), completed, len(rsids) - completed - len(any_failed),
           len(any_failed)).write(args.report)
    full_failed = [r for r in rsids if fully_failed(r)]
    with_hits = sum(1 for r in rsids if (dbsnp.get(r) or litvar.get(r)))
    print(f"Done: {rows} pmid row(s) across {with_hits}/{len(rsids)} rsID(s) "
          f"(dbsnp links={d_tot}, litvar links={l_tot}); "
          f"{len(any_failed)} rsID(s) had a source error, "
          f"{len(full_failed)} with no data from any source.", file=sys.stderr)

    # Fail loud only if NO rsID got data from any selected source.
    if full_failed and len(full_failed) == len(rsids):
        print("ERROR: all rsID queries failed (no data retrieved).",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
