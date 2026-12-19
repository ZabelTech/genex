#!/usr/bin/env python3
"""Download open-access full-text XML for a list of PMIDs.

Takes PMIDs (stdin: bare list or the rsid_to_pmid.py TSV; and/or --from-sqlite a
pubmed.sqlite made by pmid_metadata.py), resolves each PMID to a PMC id, and for
the ones whose full text is publicly available in PubMed Central, downloads the
full JATS XML. With --from-sqlite, the metadata DB's PMID->PMCID mapping is taken
as authoritative — only PMIDs absent from it are resolved via the ID Converter,
so the slow resolution pass is skipped when metadata ran first.

Two download backends (--source):
  s3 (default) — fetch the article XML straight from the PMC Open Access bucket
    on AWS (s3://pmc-oa-opendata, public over HTTPS, no auth). The bucket holds
    exactly the OA subset, so presence == open access. It has no per-IP rate
    cap, so this scales to whole-genome jobs (100k+ articles in minutes) where
    efetch would take hours and get throttled.
  efetch — fetch via E-utilities efetch (db=pmc); the older path, NCBI rate
    limited. PMC's efetch returns the body only for OA articles, so "has a
    <body>" is the availability gate.
Both yield the same unprefixed-namespace JATS XML, so the manifest/license
handling is shared.

Outputs into --outdir: one PMC<id>.xml per downloaded article + a SQLite
`manifest.sqlite` recording every PMID's outcome (downloaded / not_open_access /
no_pmcid / error), file path, and license. Stdlib only.

  rsid_to_pmid.py rs429358 | pmc_fulltext.py --outdir fulltext

NCBI etiquette (PMID->PMCID resolution + efetch backend): set NCBI_EMAIL and
(optionally) NCBI_API_KEY, or pass --email / --api-key, to identify yourself and
raise the rate limit. The s3 backend itself needs no key.

NOTE: the NCBI HTTP scaffolding here duplicates rsid_to_pmid.py / pmid_metadata.py;
a shared ncbi_eutils module would be worth extracting across the three scripts.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import http.client
import os
import re
import sqlite3
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections.abc import Callable
from datetime import datetime, timezone
from functools import partial
from itertools import islice
from typing import NotRequired, TypedDict

import ncbi_eutils as ncbi
from mcp_server.artifacts import Counts

IDCONV = "https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/"
USER_AGENT = "pmc_fulltext/1.0 (+https://github.com/; stdlib urllib)"

# PMC Open Access subset on AWS — public bucket, plain HTTPS, no auth, no rate
# cap. Each OA article lives under a per-version prefix:
#   PMC<id>.<v>/PMC<id>.<v>.{xml,txt,pdf,json} (+ figure assets)
S3_BASE = "https://pmc-oa-opendata.s3.amazonaws.com"
S3_RETRIES = 4             # attempts per S3 HTTP call (transient errors only)
S3_WORKERS = 200           # default concurrency for the s3 backend (no rate cap)
# Article xml key: "PMC<id>.<v>/PMC<id>.<v>.xml". The backref pins the filename to
# the version dir, so a supplementary *.xml in the same prefix can't be mistaken
# for the article body; group(2) is the version.
_S3_VER_RE = re.compile(r"^((?:PMC)?\d+\.(\d+))/\1\.xml$", re.IGNORECASE)

IDCONV_BATCH = 200         # PMIDs per ID Converter request
PMID_RE = re.compile(r"^\d+$")
RSID_RE = re.compile(r"^rs\d+$", re.IGNORECASE)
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
            if RSID_RE.match(tok):
                # No-hit TSV row "rsid<TAB><TAB>" whose empty pmid/source columns
                # were dropped by the strip() above, leaving just the rsid.
                # Expected (that rsid has no publications), not malformed input.
                print(f"NOTE: {tok} has no PMID", file=sys.stderr)
            else:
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
def _pmcid_record(record: object, requested: set[str]) -> tuple[str, str | None] | None:
    if not isinstance(record, dict):
        return None
    pmid = str(record.get("pmid") or record.get("requested-id"))
    if pmid not in requested:
        return None
    identifier: object = record.get("pmcid")
    if identifier not in (None, ""):
        if isinstance(identifier, (int, str)) and re.fullmatch(r"(?:PMC)?[0-9]+", str(identifier)):
            return pmid, str(identifier)
        return None

    error = record.get("errmsg")
    status = record.get("status")
    if error == "not found":
        return pmid, None
    if error in (None, "") and (status == "ok" or (status is None and "pmcid" in record)):
        return pmid, None
    return None


def _decode_pmcids(data: object, batch: list[str]) -> dict[str, str | None]:
    if not isinstance(data, dict) or data.get("status", "ok") != "ok":
        return {}
    records: object = data.get("records")
    if not isinstance(records, list):
        return {}
    requested = set(batch)
    found: dict[str, str | None] = {}
    for record in records:
        decoded = _pmcid_record(record, requested)
        if decoded is not None:
            pmid, pmcid = decoded
            found[pmid] = pmcid
    return found


def resolve_pmcids(pmids: list[str], params: dict[str, str],
                   interval: float) -> dict[str, str | None]:
    """Return None for a confirmed miss. Omitted IDs failed resolution."""
    found: dict[str, str | None] = {}
    for i in range(0, len(pmids), IDCONV_BATCH):
        batch = pmids[i:i + IDCONV_BATCH]
        q = {**params, "ids": ",".join(batch), "idtype": "pmid",
             "versions": "no", "format": "json"}
        url = IDCONV + "?" + urllib.parse.urlencode(q)
        try:
            data: object = ncbi.get_json(url, user_agent=USER_AGENT, min_interval=interval)
        except (OSError, http.client.HTTPException, ValueError) as e:
            print(f"WARNING: ID Converter batch failed ({len(batch)} PMIDs): {e}",
                  file=sys.stderr)
            continue
        found.update(_decode_pmcids(data, batch))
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
    reference = lic.find(f"{_ALI}license_ref")
    url = lic.get(f"{_XLINK}href") or None
    if not url and reference is not None:
        url = reference.text or reference.get(f"{_XLINK}href")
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


# ─── S3 Open-Access bucket full text ──────────────────────────────────────
def _s3_http(url: str) -> tuple[int, bytes | None]:
    """GET an S3 URL. Returns (http_status, body_or_None). 404/4xx (except 429)
    return their code with body=None — a definitive answer, not retried.
    Transient network errors and 5xx/429 are retried with backoff; the last is
    raised if all attempts fail."""
    last_err: Exception | None = None
    for attempt in range(S3_RETRIES):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                return resp.status, resp.read()
        except urllib.error.HTTPError as e:
            if e.code != 429 and e.code < 500:
                return e.code, None  # 404 / 403 etc. — definitive
            last_err = e
        except (urllib.error.URLError, TimeoutError, ConnectionError,
                http.client.HTTPException) as e:
            last_err = e
        if attempt < S3_RETRIES - 1:
            time.sleep(2 ** attempt)  # 1s, 2s, 4s
    assert last_err is not None
    raise last_err


def _s3_latest_xml_key(pmc: str) -> str | None:
    """List the bucket for all versions of `pmc` (e.g. 'PMC8101261') and return
    the .xml object key of the highest version, or None if the article isn't in
    the OA bucket (so: not open access)."""
    # One unpaginated ListObjectsV2 (max 1000 keys). An article prefix holds only
    # its own files across versions (a handful to dozens), so truncation can't
    # happen in practice; not worth a continuation-token loop.
    url = f"{S3_BASE}/?list-type=2&prefix={urllib.parse.quote(pmc + '.')}"
    code, body = _s3_http(url)
    if code != 200 or not body or not ET.fromstring(body).tag.endswith("ListBucketResult"):
        raise ValueError(f"S3 listing failed (HTTP {code})")
    best_ver, best_key = -1, None
    for key in re.findall(r"<Key>([^<]+)</Key>", body.decode("utf-8", "replace")):
        m = _S3_VER_RE.match(key)
        if m and int(m.group(2)) > best_ver:
            best_ver, best_key = int(m.group(2)), key
    return best_key


def s3_fetch_fulltext(pmcid: str) -> tuple[str, bytes | None, str | None,
                                           str | None, str | None]:
    """Return (status, xml_bytes, license, license_url, note) for one PMCID by
    fetching from the PMC OA S3 bucket. Presence in the bucket == open access.

    status: 'downloaded' (xml_bytes set) | 'not_open_access' | 'error'."""
    pmc = pmcid if pmcid.upper().startswith("PMC") else f"PMC{pmcid}"
    # Fast path: GET version .1 directly — one request, no listing. Almost every
    # article is single-version; for the rare re-versioned ones .1 is retained
    # alongside .2+ and is taken here. We accept serving .1 (a valid OA copy) for
    # those rather than a bucket listing per article, which would double the
    # request count across a 100k-article job for a tiny minority's newer text.
    code, raw = _s3_http(f"{S3_BASE}/{pmc}.1/{pmc}.1.xml")
    if code == 404:
        # No .1 — either the article starts at a higher version, or it's simply
        # not in the OA subset; one listing distinguishes the two (returning the
        # latest version's key, or None == not open access).
        key = _s3_latest_xml_key(pmc)
        if key is None:
            return "not_open_access", None, None, None, None
        code, raw = _s3_http(f"{S3_BASE}/{urllib.parse.quote(key)}")
    if code != 200 or raw is None:
        return "error", None, None, None, f"S3 HTTP {code}"
    # Reject truncated downloads even on HTTP success.
    lic = lic_url = None
    try:
        root = ET.fromstring(raw)
        article = root if root.tag == "article" else root.find(".//article")
        if article is None:
            return "error", None, None, None, "no article"
        lic, lic_url = extract_license(article)
    except ET.ParseError:
        return "error", None, None, None, "invalid XML"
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


class _ManifestRow(TypedDict):
    pmid: str
    pmcid: str | None
    status: str
    fetched_utc: str
    format: NotRequired[str]
    path: NotRequired[str]
    license: NotRequired[str | None]
    license_url: NotRequired[str | None]
    bytes: NotRequired[int]
    note: NotRequired[str | None]


_BackendResult = tuple[str, bytes | None, str | None, str | None, str | None]
_Article = tuple[_ManifestRow, bytes | None]


def record(conn: sqlite3.Connection, row: _ManifestRow) -> None:
    conn.execute(
        "INSERT OR REPLACE INTO fulltext(pmid,pmcid,status,format,path,license,"
        "license_url,bytes,fetched_utc,note) VALUES (?,?,?,?,?,?,?,?,?,?)",
        (row["pmid"], row.get("pmcid"), row["status"], row.get("format"),
         row.get("path"), row.get("license"), row.get("license_url"),
         row.get("bytes"), row["fetched_utc"], row.get("note")))


def _read_pmc_inputs(paths: list[str], input_db: str | None
                     ) -> tuple[dict[str, str | None], set[str]]:
    """Read deduplicated PMIDs and identify authoritative SQLite assignments."""
    pmcid_map: dict[str, str | None] = {}
    sqlite_pmids: set[str] = set()
    if input_db:
        for pmid, pmcid in read_sqlite_pmids(input_db):
            pmcid_map.setdefault(pmid, None)
            if pmcid:
                pmcid_map[pmid] = pmcid
            sqlite_pmids.add(pmid)
    input_pmids, _ = extract_pmids(read_lines(paths))
    for pmid in input_pmids:
        pmcid_map.setdefault(pmid, None)
    return pmcid_map, sqlite_pmids


def _fetch_article(pmid: str, pmcid: str | None, unresolved: bool, now: str,
                   fetch: Callable[[str], _BackendResult]) -> _Article:
    """Resolve the outcome for one PMID in a worker, without writing files or SQL."""
    row: _ManifestRow = {"pmid": pmid, "pmcid": pmcid, "fetched_utc": now, "status": "error"}
    if unresolved or (pmcid and not re.fullmatch(r"(?:PMC)?[0-9]+", pmcid)):
        row["note"] = "PMCID resolution failed"
        return row, None
    if not pmcid:
        row["status"] = "no_pmcid"
        return row, None
    try:
        status, raw, license_label, license_url, note = fetch(pmcid)
    except Exception as e:  # noqa: BLE001 — record the error, keep going
        row["note"] = str(e)
        return row, None
    row.update({"status": status, "license": license_label, "license_url": license_url,
                "note": note})
    return row, (raw if status == "downloaded" else None)


def _write_article(conn: sqlite3.Connection, outdir: str, article: _Article) -> None:
    row, raw = article
    if raw is not None:
        pmcid = row["pmcid"]
        assert pmcid is not None
        fname = f"{pmcid if pmcid.upper().startswith('PMC') else 'PMC' + pmcid}.xml"
        with open(os.path.join(outdir, fname), "wb") as fh:
            fh.write(raw)
        row.update({"format": "jats-xml", "path": fname, "bytes": len(raw)})
    record(conn, row)


def _collect_results(conn: sqlite3.Connection, outdir: str, pmids: list[str], workers: int,
                     fetch_one: Callable[[str], _Article]) -> dict[str, int]:
    counts = {"downloaded": 0, "not_open_access": 0, "no_pmcid": 0, "error": 0}
    done = 0
    t0 = time.monotonic()
    n = len(pmids)
    # Bounded sliding window. Submitting all PMIDs up front and holding their
    # futures retains every downloaded article's raw XML bytes until the loop
    # ends, so memory grows with the corpus and OOMs at whole-genome scale
    # (worker count is irrelevant — it's the retained results, not concurrency).
    # Keep only ~2x workers in flight; each result is freed as its future is popped.
    win = max(2, workers) * 2
    pending = iter(pmids)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        inflight = {ex.submit(fetch_one, p): p for p in islice(pending, win)}
        while inflight:
            completed, _ = concurrent.futures.wait(
                inflight, return_when=concurrent.futures.FIRST_COMPLETED)
            for fut in completed:
                inflight.pop(fut)
                article = fut.result()
                _write_article(conn, outdir, article)
                status = article[0]["status"]
                counts[status] = counts.get(status, 0) + 1
                done += 1
                if done % 200 == 0 or done == n:
                    conn.commit()
                    rate = done / max(1e-9, time.monotonic() - t0)
                    print(f"\r  {done}/{n} ({rate:.0f}/s) "
                          f"downloaded={counts['downloaded']} "
                          f"oa_no={counts['not_open_access']} "
                          f"no_pmcid={counts['no_pmcid']} err={counts['error']}",
                          end="", file=sys.stderr)
                nxt = next(pending, None)
                if nxt is not None:
                    inflight[ex.submit(fetch_one, nxt)] = nxt
    print(file=sys.stderr)

    return counts


# ─── main ──────────────────────────────────────────────────────────────────
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Download open-access full-text XML for PMIDs into --outdir.")
    ap.add_argument("paths", nargs="*", metavar="FILE",
                    help="files of PMIDs / rsid_to_pmid.py TSV (default: stdin)")
    ap.add_argument("--from-sqlite", metavar="PATH",
                    help="read pmid+pmcid from a pubmed.sqlite (pmid_metadata.py) and "
                         "treat it as authoritative: PMIDs it lists are NOT re-resolved "
                         "(a row with no pmcid means PubMed records no PMC id for it), "
                         "so only PMIDs absent from it hit the ID Converter")
    ap.add_argument("--outdir", default="fulltext", metavar="DIR",
                    help="output dir for XML files + manifest.sqlite (default: fulltext)")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL"),
                    help="contact email for NCBI (or $NCBI_EMAIL)")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"),
                    help="NCBI API key for a higher rate limit (or $NCBI_API_KEY)")
    ap.add_argument("--source", choices=("s3", "efetch"), default="s3",
                    help="full-text backend: s3 = PMC OA bucket on AWS "
                         "(default, no rate cap); efetch = E-utilities db=pmc")
    ap.add_argument("--workers", type=int, default=0,
                    help="concurrent fetches (default: 200 for s3, 1 for efetch; "
                         "efetch stays under NCBI's global rate cap regardless)")
    ap.add_argument("--report", metavar="PATH", help="write JSON item counts for the upload worker")
    args = ap.parse_args(argv)
    workers = args.workers or (S3_WORKERS if args.source == "s3" else 1)

    try:
        pmcid_map, sqlite_pmids = _read_pmc_inputs(args.paths, args.from_sqlite)
    except (sqlite3.Error, OSError) as e:
        print(f"ERROR: could not read input: {e}", file=sys.stderr)
        return 2

    pmids = list(pmcid_map)
    if not pmids:
        print("ERROR: no valid PMIDs given.", file=sys.stderr)
        return 2

    params = ncbi.etiquette_params("pmc_fulltext", args.email, args.api_key)
    interval = ncbi.rate_interval(args.api_key)

    # Resolve PMCIDs only for PMIDs we have no PMCID for AND that --from-sqlite
    # didn't already cover. A PMID present in that metadata DB is authoritative —
    # a NULL pmcid there means PubMed records no PMC id for it (not in PMC), so we
    # trust that rather than re-querying the ID Converter. This skips the slow
    # idconv pass entirely when metadata (which captures pmcid) ran first; only
    # PMIDs that metadata missed fall through to resolution.
    need = [p for p, c in pmcid_map.items() if not c and p not in sqlite_pmids]
    unresolved = set(need)
    if need:
        print(f"Resolving PMCIDs for {len(need)} PMID(s) ...", file=sys.stderr)
        for pmid, pmcid in resolve_pmcids(need, params, interval).items():
            pmcid_map[pmid] = pmcid
            unresolved.discard(pmid)

    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    print(f"Fetching full text for {len(pmids)} PMID(s) into {outdir}/ via "
          f"{args.source} ({workers} worker(s)) ...", file=sys.stderr)

    fetch = (s3_fetch_fulltext if args.source == "s3"
             else partial(fetch_fulltext, params=params, interval=interval))

    def fetch_one(pmid: str) -> _Article:
        return _fetch_article(pmid, pmcid_map[pmid], pmid in unresolved, now, fetch)

    conn = sqlite3.connect(os.path.join(outdir, "manifest.sqlite"))
    try:
        conn.execute("PRAGMA journal_mode=MEMORY")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript(DDL)

        counts = _collect_results(conn, outdir, pmids, workers, fetch_one)
        conn.executemany("INSERT OR REPLACE INTO meta(key,value) VALUES (?,?)", [
            ("updated_utc", now), ("requested", str(len(pmids))),
            ("backend", args.source),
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

    Counts(len(pmids), counts["downloaded"], counts["not_open_access"] + counts["no_pmcid"],
           counts["error"]).write(args.report)
    # Fail loud only if every attempt errored.
    if counts["error"] == len(pmids):
        print("ERROR: all PMIDs errored.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
