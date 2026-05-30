#!/usr/bin/env python3
"""Download open-access full-text XML for a list of PMIDs.

Takes PMIDs (stdin: bare list or the rsid_to_pmid.py TSV; and/or --from-sqlite a
pubmed.sqlite made by pmid_metadata.py), resolves each PMID to a PMC id, and for
the ones whose full text is publicly available in PubMed Central, downloads the
full JATS XML via efetch (db=pmc). PMC's efetch returns the article body only for
open-access articles, so "has a <body>" is the availability gate.

Outputs into --outdir: one PMC<id>.xml per downloaded article + a SQLite
`manifest.sqlite` recording every PMID's outcome (downloaded / not_open_access /
no_pmcid / error), file path, and license. Stdlib only.

  rsid_to_pmid.py rs429358 | pmc_fulltext.py --outdir fulltext

NCBI etiquette: set NCBI_EMAIL and (optionally) NCBI_API_KEY, or pass
--email / --api-key, to identify yourself and raise the rate limit.

NOTE: the NCBI HTTP scaffolding here duplicates rsid_to_pmid.py / pmid_metadata.py;
a shared ncbi_eutils module would be worth extracting across the three scripts.
"""

from __future__ import annotations

import argparse
import os
import re
import sqlite3
import sys
import urllib.parse
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

import ncbi_eutils as ncbi

IDCONV = "https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/"
USER_AGENT = "pmc_fulltext/1.0 (+https://github.com/; stdlib urllib)"

IDCONV_BATCH = 200         # PMIDs per ID Converter request
PMID_RE = re.compile(r"^\d+$")
TSV_HEADER = "rsid\tpmid\tsource"
# JATS may carry the ALI namespace for license_ref.
_ALI = "{http://www.niso.org/schemas/ali/1.0/}"
_XLINK = "{http://www.w3.org/1999/xlink}"


# ─── Input ────────────────────────────────────────────────────────────────
def read_lines(paths: list[str]) -> list[str]:
    if not paths:
        return sys.stdin.read().splitlines()
    out: list[str] = []
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            out.extend(fh.read().splitlines())
    return out


def extract_pmids(lines: list[str]) -> tuple[list[str], int]:
    """PMIDs from rsid_to_pmid.py TSV (pmid column) or a bare list, deduped."""
    seen: set[str] = set()
    out: list[str] = []
    skipped = 0
    for raw in lines:
        line = raw.strip()
        if not line or line == TSV_HEADER:
            continue
        tok = line.split("\t")[1].strip() if "\t" in line else line
        if not tok:
            continue
        if not PMID_RE.match(tok):
            skipped += 1
            print(f"WARNING: skipping non-PMID token: {tok!r}", file=sys.stderr)
            continue
        if tok not in seen:
            seen.add(tok)
            out.append(tok)
    return out, skipped


def read_sqlite_pmids(path: str) -> list[tuple[str, str | None]]:
    """(pmid, pmcid) rows from a pubmed.sqlite articles table."""
    conn = sqlite3.connect(f"file:{urllib.parse.quote(path)}?mode=ro", uri=True)
    try:
        rows = conn.execute(
            "SELECT pmid, pmcid FROM articles WHERE pmid IS NOT NULL").fetchall()
    finally:
        conn.close()
    return [(str(p), (str(c) if c else None)) for p, c in rows]


# ─── PMID -> PMCID via the ID Converter ───────────────────────────────────
def resolve_pmcids(pmids: list[str], params: dict[str, str],
                   interval: float) -> dict[str, str]:
    """Map PMID -> PMCID for as many as PMC knows. Missing ones are simply absent
    from the result. A failed batch warns and is skipped."""
    found: dict[str, str] = {}
    for i in range(0, len(pmids), IDCONV_BATCH):
        batch = pmids[i:i + IDCONV_BATCH]
        q = {**params, "ids": ",".join(batch), "idtype": "pmid",
             "versions": "no", "format": "json"}
        url = IDCONV + "?" + urllib.parse.urlencode(q)
        try:
            data = ncbi.get_json(url, user_agent=USER_AGENT, min_interval=interval)
        except Exception as e:  # noqa: BLE001 — degrade this batch, keep going
            print(f"WARNING: ID Converter batch failed ({len(batch)} PMIDs): {e}",
                  file=sys.stderr)
            continue
        for rec in data.get("records", []):
            pmid, pmcid = rec.get("pmid"), rec.get("pmcid")
            if pmid and pmcid:
                found[str(pmid)] = str(pmcid)
    return found


# ─── efetch full text + license ───────────────────────────────────────────
# NOTE: PMC's efetch JATS comes back WITHOUT a default namespace, so the lookups
# below use unprefixed tags (`article`, `body`, `permissions/license`, ...). Only
# xlink:/ali: attributes are namespaced. If NCBI ever emits JATS with a default
# namespace these finds would silently miss; main() warns if that ever shows up
# (articles parsed but no <body> ever seen).
def extract_license(article: ET.Element) -> tuple[str | None, str | None]:
    """(license, license_url) from JATS article-meta/permissions, best-effort."""
    lic = article.find(".//permissions/license")
    if lic is None:
        return None, None
    url = (lic.get(f"{_XLINK}href")
           or (lic.findtext(f"{_ALI}license_ref") or None)
           or (lic.find(f"{_ALI}license_ref").get(f"{_XLINK}href")
               if lic.find(f"{_ALI}license_ref") is not None else None))
    label = lic.get("license-type")
    if not label:
        text = " ".join("".join(p.itertext()) for p in lic.findall("license-p"))
        label = " ".join(text.split())[:300] or None
    return label, url


def fetch_fulltext(pmcid: str, params: dict[str, str],
                   interval: float) -> tuple[str, bytes | None, str | None,
                                             str | None, str | None]:
    """Return (status, xml_bytes, license, license_url, note) for one PMCID.

    status: 'downloaded' (xml_bytes set) | 'not_open_access' | 'error'."""
    num = pmcid[3:] if pmcid.upper().startswith("PMC") else pmcid
    q = {**params, "db": "pmc", "id": num, "retmode": "xml"}
    url = f"{ncbi.EUTILS}/efetch.fcgi?" + urllib.parse.urlencode(q)
    try:
        raw = ncbi.request(url, user_agent=USER_AGENT, min_interval=interval)
        root = ET.fromstring(raw)
    except Exception as e:  # noqa: BLE001
        return "error", None, None, None, str(e)
    article = root.find(".//article")
    if article is None:
        # An <error> element or empty set — no retrievable article.
        return "error", None, None, None, "no <article> in efetch response"
    if article.find(".//body") is None:
        return "not_open_access", None, None, None, None
    lic, lic_url = extract_license(article)
    return "downloaded", raw, lic, lic_url, None


# ─── SQLite manifest ────────────────────────────────────────────────────────
DDL = """
CREATE TABLE IF NOT EXISTS fulltext (
    pmid        TEXT PRIMARY KEY,
    pmcid       TEXT,
    status      TEXT,
    format      TEXT,
    path        TEXT,
    license     TEXT,
    license_url TEXT,
    bytes       INTEGER,
    fetched_utc TEXT,
    note        TEXT
);
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
"""


def record(conn: sqlite3.Connection, row: dict) -> None:
    conn.execute(
        "INSERT OR REPLACE INTO fulltext(pmid,pmcid,status,format,path,license,"
        "license_url,bytes,fetched_utc,note) VALUES (?,?,?,?,?,?,?,?,?,?)",
        (row["pmid"], row.get("pmcid"), row["status"], row.get("format"),
         row.get("path"), row.get("license"), row.get("license_url"),
         row.get("bytes"), row["fetched_utc"], row.get("note")))


# ─── main ──────────────────────────────────────────────────────────────────
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Download open-access full-text XML for PMIDs into --outdir.")
    ap.add_argument("paths", nargs="*", metavar="FILE",
                    help="files of PMIDs / rsid_to_pmid.py TSV (default: stdin)")
    ap.add_argument("--from-sqlite", metavar="PATH",
                    help="also read pmid+pmcid from a pubmed.sqlite (pmid_metadata.py)")
    ap.add_argument("--outdir", default="fulltext", metavar="DIR",
                    help="output dir for XML files + manifest.sqlite (default: fulltext)")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                    help="contact email for NCBI (or $NCBI_EMAIL)")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                    help="NCBI API key for a higher rate limit (or $NCBI_API_KEY)")
    args = ap.parse_args(argv)

    # Gather {pmid: pmcid_or_None}, deduped by PMID.
    pmcid_map: dict[str, str | None] = {}
    try:
        if args.from_sqlite:
            for pmid, pmcid in read_sqlite_pmids(args.from_sqlite):
                pmcid_map.setdefault(pmid, None)
                if pmcid:
                    pmcid_map[pmid] = pmcid
        stdin_pmids, skipped = extract_pmids(read_lines(args.paths))
    except (sqlite3.Error, OSError) as e:
        print(f"ERROR: could not read input: {e}", file=sys.stderr)
        return 2
    for pmid in stdin_pmids:
        pmcid_map.setdefault(pmid, None)

    pmids = list(pmcid_map)
    if not pmids:
        print("ERROR: no valid PMIDs given.", file=sys.stderr)
        return 2

    params = ncbi.etiquette_params("pmc_fulltext", args.email, args.api_key)
    interval = ncbi.rate_interval(args.api_key)

    # Resolve PMCIDs for PMIDs we don't already have one for.
    need = [p for p, c in pmcid_map.items() if not c]
    if need:
        print(f"Resolving PMCIDs for {len(need)} PMID(s) ...", file=sys.stderr)
        for pmid, pmcid in resolve_pmcids(need, params, interval).items():
            pmcid_map[pmid] = pmcid

    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    counts = {"downloaded": 0, "not_open_access": 0, "no_pmcid": 0, "error": 0}

    print(f"Fetching full text for {len(pmids)} PMID(s) into {outdir}/ ...",
          file=sys.stderr)
    conn = sqlite3.connect(os.path.join(outdir, "manifest.sqlite"))
    try:
        conn.execute("PRAGMA journal_mode=MEMORY")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript(DDL)

        for pmid in pmids:
            pmcid = pmcid_map[pmid]
            row = {"pmid": pmid, "pmcid": pmcid, "fetched_utc": now}
            try:
                if not pmcid:
                    row["status"] = "no_pmcid"
                else:
                    status, raw, lic, lic_url, note = fetch_fulltext(
                        pmcid, params, interval)
                    row.update(status=status, license=lic, license_url=lic_url,
                               note=note)
                    if status == "downloaded" and raw is not None:
                        fname = f"{pmcid if pmcid.upper().startswith('PMC') else 'PMC' + pmcid}.xml"
                        fpath = os.path.join(outdir, fname)
                        with open(fpath, "wb") as fh:
                            fh.write(raw)
                        row.update(format="jats-xml", path=fname, bytes=len(raw))
                record(conn, row)
                conn.commit()
            except Exception as e:  # noqa: BLE001 — keep going, record the error
                conn.rollback()
                row.update(status="error", note=str(e))
                record(conn, row)
                conn.commit()
            counts[row["status"]] = counts.get(row["status"], 0) + 1
            print(f"  {pmid} ({pmcid or '-'}): {row['status']}", file=sys.stderr)

        conn.executemany("INSERT OR REPLACE INTO meta(key,value) VALUES (?,?)", [
            ("updated_utc", now), ("requested", str(len(pmids))),
            *[(f"n_{k}", str(v)) for k, v in counts.items()],
        ])
        conn.commit()
    finally:
        conn.close()

    print(f"Done: {counts['downloaded']} downloaded, "
          f"{counts['not_open_access']} not open access, "
          f"{counts['no_pmcid']} no PMCID, {counts['error']} error "
          f"(of {len(pmids)}). Manifest: {os.path.join(outdir, 'manifest.sqlite')}",
          file=sys.stderr)

    # Sanity check on the unprefixed-tag assumption: we parsed articles
    # (downloaded + not_open_access) but never found a <body>. Usually means the
    # batch is genuinely all non-OA, but it's also what a JATS namespace shift
    # would look like — surface it rather than silently reporting 0 downloads.
    if counts["downloaded"] == 0 and counts["not_open_access"] > 0:
        print(f"NOTE: parsed {counts['not_open_access']} article(s) but found no "
              "<body> in any — all flagged not_open_access. If you expected "
              "open-access full text, verify the PMC XML format (namespace?).",
              file=sys.stderr)

    # Fail loud only if every attempt errored.
    if counts["error"] == len(pmids):
        print("ERROR: all PMIDs errored.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
