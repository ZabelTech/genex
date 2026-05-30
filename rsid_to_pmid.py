#!/usr/bin/env python3
"""Look up PubMed IDs (PMIDs) for a list of dbSNP rsIDs.

Reads rsIDs from stdin (one per line) or from a result.sqlite produced by the
annotation app (--from-sqlite), then for each rsID collects PMIDs from two NCBI
sources, labelling where each came from:

  dbsnp  — curated citations, via E-utilities elink (dbfrom=snp, db=pubmed)
  litvar — text-mined mentions, via the LitVar2 API

Output is TSV: rsid<TAB>pmid<TAB>source, one row per (rsid, pmid). rsIDs with no
PMIDs appear once with empty pmid/source. Stdlib only.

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

import ncbi_eutils as ncbi

LITVAR = "https://www.ncbi.nlm.nih.gov/research/litvar2-api"
USER_AGENT = "rsid_to_pmid/1.0 (+https://github.com/; stdlib urllib)"

# rsIDs per elink request. Kept modest because ids go in the GET query string
# (~12 chars each); for much larger batches NCBI recommends POST instead.
ELINK_BATCH = 200
LITVAR_INTERVAL = 0.34     # LitVar2 ~3 req/s
RSID_RE = re.compile(r"^rs(\d+)$", re.IGNORECASE)
SPLIT_RE = re.compile(r"[;,\s]+")


# ─── Input ────────────────────────────────────────────────────────────────
def read_rsids_stdin() -> list[str]:
    return sys.stdin.read().splitlines()


def read_rsids_sqlite(path: str) -> list[str]:
    """Distinct non-null rsid values from a result.sqlite variants table."""
    conn = sqlite3.connect(f"file:{urllib.parse.quote(path)}?mode=ro", uri=True)
    try:
        rows = conn.execute(
            "SELECT DISTINCT rsid FROM variants WHERE rsid IS NOT NULL"
        ).fetchall()
    finally:
        conn.close()
    return [r[0] for r in rows]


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
def query_dbsnp(rsids: list[str], params: dict[str, str], min_interval: float,
                results: dict[str, set[str]]) -> list[str]:
    """Populate results[rsid] with PMIDs from elink (snp -> pubmed).

    Returns rsIDs whose batch failed entirely (after retries)."""
    failed: list[str] = []
    num_to_rsid = {rsid[2:]: rsid for rsid in rsids}
    nums = list(num_to_rsid)
    for i in range(0, len(nums), ELINK_BATCH):
        batch = nums[i:i + ELINK_BATCH]
        query = ([("dbfrom", "snp"), ("db", "pubmed"), ("retmode", "json")]
                 + [("id", n) for n in batch] + list(params.items()))
        url = f"{ncbi.EUTILS}/elink.fcgi?" + urllib.parse.urlencode(query)
        try:
            data = ncbi.get_json(url, user_agent=USER_AGENT, min_interval=min_interval)
        except Exception as e:  # noqa: BLE001 — degrade this batch, keep going
            print(f"WARNING: elink batch failed ({len(batch)} rsIDs): {e}",
                  file=sys.stderr)
            failed.extend(num_to_rsid[n] for n in batch)
            continue
        for linkset in data.get("linksets", []):
            ls_ids = linkset.get("ids") or []
            if not ls_ids:
                continue
            rsid = num_to_rsid.get(str(ls_ids[0]))
            if rsid is None:
                continue
            for ldb in linkset.get("linksetdbs", []):
                if str(ldb.get("linkname", "")).startswith("snp_pubmed"):
                    for pmid in ldb.get("links", []):
                        results[rsid].add(str(pmid))
    return failed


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
    return {str(p) for p in data.get("pmids", [])}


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


def write_tsv(out, rsids: list[str], dbsnp: dict[str, set[str]],
              litvar: dict[str, set[str]]) -> tuple[int, int, int]:
    """Write rsid/pmid/source rows. Returns (pmid_rows, dbsnp_total, litvar_total)."""
    out.write("rsid\tpmid\tsource\n")
    pmid_rows = dbsnp_total = litvar_total = 0
    for rsid in rsids:
        dh, lh = dbsnp.get(rsid, set()), litvar.get(rsid, set())
        dbsnp_total += len(dh)
        litvar_total += len(lh)
        all_pmids = dh | lh
        if not all_pmids:
            out.write(f"{rsid}\t\t\n")
            continue
        for pmid in sorted(all_pmids, key=int):
            src = ";".join(s for s, hit in (("dbsnp", pmid in dh),
                                            ("litvar", pmid in lh)) if hit)
            out.write(f"{rsid}\t{pmid}\t{src}\n")
            pmid_rows += 1
    return pmid_rows, dbsnp_total, litvar_total


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Look up PubMed IDs for dbSNP rsIDs (dbSNP citations + LitVar2).")
    ap.add_argument("--from-sqlite", metavar="PATH",
                    help="read distinct rsids from a result.sqlite variants table "
                         "instead of stdin")
    ap.add_argument("--source", choices=("dbsnp", "litvar", "both"), default="both",
                    help="which source(s) to query (default: both)")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                    help="contact email for NCBI E-utilities (or $NCBI_EMAIL)")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                    help="NCBI API key for a higher rate limit (or $NCBI_API_KEY)")
    ap.add_argument("-o", "--output", metavar="PATH",
                    help="write TSV here instead of stdout")
    args = ap.parse_args(argv)

    # Read + normalize rsIDs.
    try:
        raw = (read_rsids_sqlite(args.from_sqlite) if args.from_sqlite
               else read_rsids_stdin())
    except (sqlite3.Error, OSError) as e:
        print(f"ERROR: could not read rsIDs: {e}", file=sys.stderr)
        return 2
    rsids, skipped = normalize(raw)
    if not rsids:
        print("ERROR: no valid rsIDs to query "
              f"({skipped} unparseable token(s)).", file=sys.stderr)
        return 2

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
    if args.output:
        with open(args.output, "w") as fh:
            rows, d_tot, l_tot = write_tsv(fh, rsids, dbsnp, litvar)
    else:
        rows, d_tot, l_tot = write_tsv(sys.stdout, rsids, dbsnp, litvar)

    # An rsID "fully failed" only if every *selected* source failed for it — a
    # single-source outage (e.g. LitVar down while dbSNP succeeds) is not fatal.
    def fully_failed(r: str) -> bool:
        return (("dbsnp" not in sources or r in dbsnp_failed)
                and ("litvar" not in sources or r in litvar_failed))

    any_failed = dbsnp_failed | litvar_failed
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
