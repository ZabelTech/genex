#!/usr/bin/env python3
"""Build data/gwas.db, the GWAS Catalog mirror of REPLICATED associations that `discover`
attaches to SNPedia insights (specs/claim-evidence/spec.md §1, decisions D1/D11/D18).

Stored: one row per (rsID, mapped ontology term) that has at least two distinct
PUBMEDIDs at p < 5e-8, at least one of them not a UK-Biobank-only report (rule R2). Only
rows whose `SNPS` is exactly one rsID count: chr:pos, ` x ` interaction and `; `
haplotype rows are dropped, because they cannot be tied to one of the person's variants.
Nothing about any allele, effect size or direction is stored: the mirror answers "has
this variant been reported for this trait, by how many publications, at what p" and
nothing else.

    build_gwas.py (--assoc PATH | --download) [--studies PATH] [--efo-map PATH]
                  [--release YYYY-MM-DD] [--out data/gwas.db] [--workdir DIR]

Exit codes (as build_clinvar.py): 0 built, 1 runtime failure (download / header / short
row / bad release date / zero pairs kept), 2 usage or missing input file. Builds into
<out>.tmp and replaces <out> only on success, so a failed run leaves an existing mirror
untouched. Stdlib only; public data only; nothing from any genome is read.

The 756 MB associations TSV inside the zip is streamed through zipfile.ZipFile.open and
never extracted to disk.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import http.client
import io
import math
import os
import re
import shutil
import sqlite3
import sys
import tempfile
import urllib.request
import zipfile
import zlib
from collections.abc import Callable, Iterable, Iterator, Sequence
from typing import NamedTuple, TextIO

RELEASES_URL = "https://ftp.ebi.ac.uk/pub/databases/gwas/releases"
LATEST_URL = RELEASES_URL + "/latest"
ASSOC_NAME = "gwas-catalog-associations_ontology-annotated-full.zip"
STUDIES_NAME = "gwas-catalog-studies-download-alternative-v1.0.2.1.tsv"
EFO_MAP_NAME = "gwas-efo-trait-mappings.tsv"

# The citation the Catalog asks for (https://www.ebi.ac.uk/gwas/docs/citation). The page
# does not show the article title, so only what was actually read is stored (research §2).
CITATION = ("Cerezo M, Sollis E, Ji Y, ... Harris LW. Nucleic Acids Res "
            "53(D1):D998-D1005 (2025), doi:10.1093/nar/gkae1070")
RULE_TEXT = "R2: >=2 PMIDs at p<5e-8, >=1 without UK Biobank"
# -log10(5e-8). The filter is STRICTLY greater, which is exactly p < 5e-8: the 9,085
# single-rsID rows whose P-VALUE reads `5E-8` carry this value and must NOT pass
# (a >= test would give 61,266 R1 pairs instead of 60,644; research §2-§3).
MLOG_CUTOFF = 7.30103
EXPECTED_PAIRS = 38_794        # research §3, measured on the 2026-12-08 release
EXPECTED_RSIDS = 25_946
WARN_FRACTION = 0.05           # the catalog releases about every two weeks

_RSID_ONLY = re.compile(r"^rs\d+$")
_DIGITS = re.compile(r"^\d+$")
_DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
_DATED_DIR = re.compile(r"/(\d{4})/(\d{2})/(\d{2})/?$")
_HREF = re.compile(r'href="(\d{2,4})/?"')

ASSOC_COLS = ("PUBMEDID", "SNPS", "SNP_ID_CURRENT", "PVALUE_MLOG", "P-VALUE",
              "MAPPED_TRAIT", "MAPPED_TRAIT_URI", "STUDY ACCESSION")
STUDY_COLS = ("STUDY ACCESSION", "COHORT")
EFO_COLS = ("EFO term", "EFO URI")

_SCHEMA = """
CREATE TABLE gwas_assoc(
  rsid TEXT NOT NULL, efo_id TEXT NOT NULL, trait TEXT NOT NULL,
  n_pmids INTEGER NOT NULL,
  best_mlog REAL NOT NULL, best_p TEXT NOT NULL,
  PRIMARY KEY (rsid, efo_id)) WITHOUT ROWID;
CREATE TABLE gwas_rsid_alias(alias TEXT PRIMARY KEY, rsid TEXT NOT NULL) WITHOUT ROWID;
CREATE TABLE gwas_meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
"""


class BuildError(Exception):
    """A runtime failure: exit 1, existing mirror untouched."""


class UsageError(Exception):
    """Bad arguments or a missing input file: exit 2."""


_Path = str | os.PathLike[str]
_Log = Callable[[str], None]


class _Pair(NamedTuple):
    mlog: float
    best_p: str
    trait: str
    pmids: dict[str, bool]


_Pairs = dict[tuple[str, str], _Pair]
_Aliases = dict[str, set[str]]
_StoredPair = tuple[str, str, str, int, float, str]


# ─── readers ─────────────────────────────────────────────────────────────────
def _columns(header: Sequence[str], required: Iterable[str], what: str) -> dict[str, int]:
    """Column name -> index, by NAME (the docs page uses different names from the file;
    research §2). A missing column aborts naming it and the file, rather than guessing."""
    idx = {name: i for i, name in enumerate(header)}
    for name in required:
        if name not in idx:
            raise BuildError(f"{what}: required column {name!r} is missing "
                             f"(columns found: {len(header)})")
    return idx


def _tsv_rows(fh: TextIO, required: Iterable[str], what: str
              ) -> tuple[dict[str, int], Iterator[tuple[int, list[str]]]]:
    """-> (col index map, iterator of (line_number, row)). Rows with the wrong field
    count abort with their line number; a completely blank line is counted, not guessed."""
    reader = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
    try:
        header = next(reader)
    except StopIteration:
        raise BuildError(f"{what}: the file is empty") from None
    idx = _columns(header, required, what)
    n = len(header)

    def rows() -> Iterator[tuple[int, list[str]]]:
        for lineno, row in enumerate(reader, start=2):
            if not row:
                continue
            if len(row) != n:
                raise BuildError(f"{what}: line {lineno} has {len(row)} fields, "
                                 f"expected {n}")
            yield lineno, row
    return idx, rows()


def _open_assoc(path: _Path) -> tuple[TextIO, Callable[[], None], str | None]:
    """-> (text stream, closer, zip member date as YYYY-MM-DD or None). A .zip is read
    through its single member without extracting it; a plain .tsv is opened directly."""
    if zipfile.is_zipfile(path):
        zf = zipfile.ZipFile(path)
        members = [i for i in zf.infolist() if not i.is_dir()]
        if len(members) != 1:
            zf.close()
            raise BuildError(f"{path}: expected one file inside the zip, found "
                             f"{len(members)}")
        info = members[0]
        raw = zf.open(info)
        stream = io.TextIOWrapper(raw, encoding="utf-8", errors="replace", newline="")
        y, m, d = info.date_time[:3]

        def close() -> None:
            stream.close()
            raw.close()
            zf.close()
        return stream, close, f"{y:04d}-{m:02d}-{d:02d}"
    fh = open(path, encoding="utf-8", errors="replace", newline="")
    return fh, fh.close, None


# D28/D39. The cohort label is free text in the catalog, and the same cohort is written
# `UKB`, `UKBB`, `UKB2`, `UK-BB`, `UKB_PPP`, `UKBB_EUR`, `UK Biobank`, `UKBiobank`,
# `UK_Biobank`, `U.K. Biobank`, `the UK Biobank`, and inside longer lists such as
# `UKB;FinnGen`. Matching only the exact tokens `UKB` and `UKBB` counted every other
# spelling as an independent cohort, so rule R2 claimed a replication it had not shown.
#
# The pattern lets a run of non-alphanumeric characters sit between ANY two letters of the
# name, and ends the abbreviation on a NON-LETTER rather than on `\b`, which is what
# `UKB_PPP` (underscore is a word character, so no boundary) and `UKB2` need. It is a
# `search`, not a `match`, so `the UK Biobank` is found too.
#
# Deliberately NOT a match on the separator-stripped string: `UK Blood Donors` collapses to
# `UKBLOODDONORS`, which starts with `UKB` while being an entirely different cohort, and
# dropping a genuine replication is as wrong as inventing one. The separator has to survive
# the comparison for the boundary to mean anything. `UKBEC` and `UKBS` are refused the same
# way: the letter after `UKB` is not `B`, so the abbreviation branch does not end there.
_SEP = r"[^A-Za-z0-9]*"
_UKB_RE = re.compile(
    rf"\bU{_SEP}K{_SEP}B{_SEP}B?(?![A-Za-z])"      # UKB, UKBB, UK-BB, UKB_PPP, UKB2
    rf"|\bU{_SEP}K{_SEP}BIOBANK",                  # UK Biobank, U.K. Biobank, UKBiobank
    re.IGNORECASE)


def _is_ukb_cohort(label: str) -> bool:
    """True when one cohort label names UK Biobank, however it is spelled, including
    sub-cohorts of the same participants (`UKB-PPP`, `UKBiobankWES`, `UKBB_EUR`). See the
    comment above for the spellings covered and the ones deliberately refused."""
    return bool(_UKB_RE.search(label))


def read_studies(path: _Path) -> dict[str, bool]:
    """STUDY ACCESSION -> True when any of its cohort labels names UK Biobank. A study
    absent from this map counts as non-UKB (and is counted in the build report). Cohort
    lists use `|` in the catalog's own column and `;` or `,` inside a label, so all three
    are treated as separators."""
    out: dict[str, bool] = {}
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        idx, rows = _tsv_rows(fh, STUDY_COLS, os.path.basename(path))
        acc_i, coh_i = idx["STUDY ACCESSION"], idx["COHORT"]
        for _lineno, row in rows:
            acc = row[acc_i].strip()
            if not acc:
                continue
            labels = re.split(r"[|;,]", row[coh_i])
            out[acc] = any(_is_ukb_cohort(t) for t in labels) or out.get(acc, False)
    return out


def read_efo_map(path: _Path) -> dict[str, str]:
    """EFO URI -> EFO term. No URI in this file carries two labels (research §2)."""
    out: dict[str, str] = {}
    with open(path, encoding="utf-8", errors="replace", newline="") as fh:
        idx, rows = _tsv_rows(fh, EFO_COLS, os.path.basename(path))
        term_i, uri_i = idx["EFO term"], idx["EFO URI"]
        for _lineno, row in rows:
            uri, term = row[uri_i].strip(), row[term_i].strip()
            if uri and term:
                out.setdefault(uri, term)
    return out


# ─── the scan ────────────────────────────────────────────────────────────────
def _efo_id(uri: str) -> str:
    return uri.rstrip("/").rsplit("/", 1)[-1]


def scan_associations(assoc_path: _Path, studies: dict[str, bool], efo_map: dict[str, str],
                      counts: dict[str, int]) -> tuple[_Pairs, _Aliases, str | None]:
    """Stream the associations file. -> (pairs, alias candidates, zip member date).

    `pairs` maps (rsid, efo_id) -> (best_mlog, best_p, trait, {pmid: non_ukb}), where
    `non_ukb` is True while NO row of that PMID FOR THIS PAIR came from a UK Biobank
    study. That is the per-pair reading of D18: a publication supports a pair through the
    rows reported for that pair, so a UKB study it ran for some other trait does not make
    it a UKB report here.
    """
    pairs: _Pairs = {}
    aliases: _Aliases = {}
    missing_studies: set[str] = set()
    stream, close, zip_date = _open_assoc(assoc_path)
    try:
        idx, rows = _tsv_rows(stream, ASSOC_COLS, os.path.basename(assoc_path))
        i_pmid, i_snps = idx["PUBMEDID"], idx["SNPS"]
        i_cur, i_mlog = idx["SNP_ID_CURRENT"], idx["PVALUE_MLOG"]
        i_p, i_trait = idx["P-VALUE"], idx["MAPPED_TRAIT"]
        i_uri, i_acc = idx["MAPPED_TRAIT_URI"], idx["STUDY ACCESSION"]
        for _lineno, row in rows:
            counts["rows_read"] += 1
            rsid = row[i_snps].strip()
            if not _RSID_ONLY.match(rsid):
                counts["rows_not_single_rsid"] += 1
                continue
            # D28: an empty PUBMEDID is not a publication. Counting it as one let a pair
            # with a single real report reach two "distinct PMIDs" and pass R2.
            pmid = row[i_pmid].strip()
            if not pmid:
                counts["rows_no_pmid"] += 1
                continue
            try:
                mlog = float(row[i_mlog])
            except (TypeError, ValueError):
                counts["rows_bad_pvalue"] += 1
                continue
            # D28: `inf` (and `nan`) are not significance values. `float("inf")` passes
            # `> MLOG_CUTOFF` and would be stored as the pair's best, so the mirror would
            # report a best p of whatever text that row carried.
            if not math.isfinite(mlog):
                counts["rows_bad_pvalue"] += 1
                continue
            if not mlog > MLOG_CUTOFF:
                counts["rows_above_threshold"] += 1
                continue
            uris = [u.strip() for u in row[i_uri].split(",") if u.strip()]
            if not uris:
                counts["rows_no_uri"] += 1
                continue
            counts["rows_kept"] += 1
            acc = row[i_acc].strip()
            if acc and acc not in studies:
                missing_studies.add(acc)
            ukb = studies.get(acc, False)
            best_p = row[i_p].strip()
            mapped = row[i_trait].strip()
            cur = row[i_cur].strip()
            if _DIGITS.match(cur) and f"rs{cur}" != rsid:
                aliases.setdefault(f"rs{cur}", set()).add(rsid)
            # D28, the composite-trait reading, stated once here and in the spec: a row
            # whose MAPPED_TRAIT is a list ("body mass index, waist-hip ratio") carries
            # one URI per trait, and this builder SPLITS it into one pair per trait,
            # attributing the row's p-value and publication to EACH of them. That is the
            # reading the GWAS Catalog's own data model implies (the association is
            # reported against every mapped trait), and it is the one the statement's
            # wording has to be true under: "reports this variant associated with
            # {trait}" is a claim about that one trait, which the row does make. The
            # alternative — treating the composite as a single trait named by the joined
            # string — would invent a phenotype no study measured. The cost of this
            # reading is that two pairs can rest on the same two publications; the
            # statement never says the publications are independent of each other, only
            # that they are distinct reports.
            for uri in uris:
                eid = _efo_id(uri)
                label = efo_map.get(uri)
                if label is None:
                    label = mapped if (len(uris) == 1 and mapped) else eid
                key = (rsid, eid)
                rec = pairs.get(key)
                if rec is None:
                    pairs[key] = _Pair(mlog, best_p, label, {pmid: not ukb})
                    continue
                if mlog > rec.mlog:
                    pairs[key] = _Pair(mlog, best_p, label, rec.pmids)
                # a PMID stays non-UKB only while every one of its rows for this pair is
                rec.pmids[pmid] = rec.pmids.get(pmid, True) and not ukb
    finally:
        close()
    counts["pairs_before_r2"] = len(pairs)
    counts["studies_missing_from_studies_file"] = len(missing_studies)
    return pairs, aliases, zip_date


def apply_r2(pairs: _Pairs, counts: dict[str, int]) -> list[_StoredPair]:
    """Rule R2 (D1/D11): keep a pair with >= 2 distinct PMIDs of which at least one is
    non-UKB for that pair. -> sorted rows for gwas_assoc."""
    out = []
    for (rsid, eid), (mlog, best_p, trait, pmids) in pairs.items():
        if len(pmids) < 2 or not any(pmids.values()):
            continue
        out.append((rsid, eid, trait, len(pmids), mlog, best_p))
    out.sort()
    counts["pairs"] = len(out)
    counts["rsids"] = len({r[0] for r in out})
    return out


def resolve_aliases(aliases: _Aliases, kept_rsids: set[str], counts: dict[str, int]
                    ) -> list[tuple[str, str]]:
    """alias -> rsid for the stored pairs only. An alias that two stored rsIDs claim is
    dropped (a direct rsID match wins at lookup time anyway)."""
    out = []
    for alias, targets in aliases.items():
        live = sorted(t for t in targets if t in kept_rsids)
        if not live:
            continue
        if len(live) > 1:
            counts["aliases_dropped"] += 1
            continue
        out.append((alias, live[0]))
    out.sort()
    counts["aliases"] = len(out)
    return out


# ─── release date ────────────────────────────────────────────────────────────
def pick_release(flag: str | None, release_dir_date: str | None, zip_date: str | None,
                 log: _Log) -> tuple[str, str]:
    """-> (YYYY-MM-DD, source). Order (spec §1.2 step 9): --release always wins; then the
    dated release directory `latest/` resolved to; then, only as a last resort and with a
    warning, the zip member's modification date (observed equal to the release date, but
    not guaranteed to be). No source at all is an error, never a file timestamp."""
    if flag:
        if not _DATE.match(flag):
            raise BuildError(f"--release {flag!r} is not a YYYY-MM-DD date")
        return flag, "flag"
    if release_dir_date:
        return release_dir_date, "release_dir"
    if zip_date:
        log(f"WARNING: no --release and no dated release directory; using the zip "
            f"member's modification date {zip_date} as the catalog release date")
        return zip_date, "zip_member"
    raise BuildError("the catalog release date is unknown: pass --release YYYY-MM-DD "
                     "(a plain TSV input carries no release date)")


def _urlopen(url: str) -> http.client.HTTPResponse:
    req = urllib.request.Request(url, headers={"User-Agent": "genoscope-build/1"})
    return urllib.request.urlopen(req, timeout=120)


def download(url: str, dest: _Path) -> None:
    with _urlopen(url) as resp, open(dest, "wb") as out:
        shutil.copyfileobj(resp, out, 1 << 20)


def resolve_latest_dir(log: _Log) -> tuple[str, str | None]:
    """Resolve `releases/latest/` to one dated directory ONCE, so all three files come
    from the same release. -> (base url, YYYY-MM-DD) or (LATEST_URL, None) when the
    mechanism does not work on this server (the caller then falls back, with a warning).
    """
    try:
        with _urlopen(LATEST_URL + "/") as resp:
            final = resp.geturl()
            resp.read(1 << 20)  # Drain the same bounded initial response before closing.
    except OSError as e:
        raise BuildError(f"cannot reach {LATEST_URL}/: {e}") from e
    m = _DATED_DIR.search(final)
    if m:
        y, mo, d = m.groups()
        return f"{RELEASES_URL}/{y}/{mo}/{d}", f"{y}-{mo}-{d}"
    # `latest/` did not redirect: walk releases/ down to the newest YYYY/MM/DD.
    parts = []
    base = RELEASES_URL
    for _level in range(3):
        try:
            with _urlopen(base + "/") as resp:
                listing = resp.read(1 << 20).decode("utf-8", "replace")
        except OSError:
            listing = ""
        names = sorted(set(_HREF.findall(listing)))
        if not names:
            log(f"WARNING: could not read the release directory listing at {base}/; "
                "falling back to latest/")
            return LATEST_URL, None
        base = f"{base}/{names[-1]}"
        parts.append(names[-1])
    if len(parts) == 3 and len(parts[0]) == 4:
        return base, f"{parts[0]}-{parts[1]}-{parts[2]}"
    log(f"WARNING: unexpected release directory layout {parts!r}; falling back to "
        "latest/")
    return LATEST_URL, None


# ─── build ───────────────────────────────────────────────────────────────────
def _remove(path: _Path) -> None:
    try:
        os.remove(path)
    except FileNotFoundError:
        pass


def _new_counts() -> dict[str, int]:
    return {"rows_read": 0, "rows_kept": 0, "rows_not_single_rsid": 0,
            "rows_bad_pvalue": 0, "rows_above_threshold": 0, "rows_no_uri": 0,
            "rows_no_pmid": 0,
            "pairs_before_r2": 0, "pairs": 0, "rsids": 0, "aliases": 0,
            "aliases_dropped": 0, "studies_missing_from_studies_file": 0}


def build_mirror(assoc_path: _Path, studies_path: _Path, efo_map_path: _Path, out_path: str,
                 *, release: str | None = None, release_dir_date: str | None = None,
                 source_url: str | None = None, log: _Log = print,
                 built_utc: str | None = None) -> dict[str, int]:
    """Build the mirror into <out>.tmp and atomically replace <out> on success. -> counts."""
    counts = _new_counts()
    studies = read_studies(studies_path)
    efo_map = read_efo_map(efo_map_path)
    pairs, aliases, zip_date = scan_associations(assoc_path, studies, efo_map, counts)
    rows = apply_r2(pairs, counts)
    pairs.clear()
    if not rows:
        raise BuildError("no (rsID, trait) pair passed rule R2; refusing to write an "
                         "empty mirror")
    alias_rows = resolve_aliases(aliases, {r[0] for r in rows}, counts)
    rel, rel_source = pick_release(release, release_dir_date, zip_date, log)
    meta = {"release": rel, "release_source": rel_source, "rule": RULE_TEXT,
            "source_url": source_url or LATEST_URL, "citation": CITATION,
            "built_utc": built_utc or datetime.datetime.now(
                datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "expected_pairs": str(EXPECTED_PAIRS), "expected_rsids": str(EXPECTED_RSIDS),
            **{k: str(v) for k, v in counts.items()}}
    tmp = out_path + ".tmp"
    _remove(tmp)
    try:
        conn = sqlite3.connect(tmp)
        try:
            conn.execute("PRAGMA journal_mode=OFF")
            conn.execute("PRAGMA synchronous=OFF")
            conn.executescript(_SCHEMA)
            conn.executemany("INSERT INTO gwas_assoc VALUES (?,?,?,?,?,?)", rows)
            conn.executemany("INSERT INTO gwas_rsid_alias VALUES (?,?)", alias_rows)
            conn.executemany("INSERT INTO gwas_meta VALUES (?,?)", sorted(meta.items()))
            conn.commit()
        finally:
            conn.close()
        os.replace(tmp, out_path)
    except BaseException:
        _remove(tmp)
        raise
    counts["size_bytes"] = os.path.getsize(out_path)
    _report(counts, rel, rel_source, out_path, log)
    return counts


def _report(c: dict[str, int], release: str, release_source: str, out_path: str, log: _Log) -> None:
    log(f"rows read {c['rows_read']:,}; kept {c['rows_kept']:,} "
        f"(dropped: not a single rsID {c['rows_not_single_rsid']:,}, "
        f"p above 5e-8 {c['rows_above_threshold']:,}, "
        f"unparsable or non-finite PVALUE_MLOG {c['rows_bad_pvalue']:,}, "
        f"no PUBMEDID {c['rows_no_pmid']:,}, "
        f"no MAPPED_TRAIT_URI {c['rows_no_uri']:,})")
    log(f"pairs before R2 {c['pairs_before_r2']:,}; after R2 {c['pairs']:,} "
        f"over {c['rsids']:,} rsIDs (expected about {EXPECTED_PAIRS:,} / "
        f"{EXPECTED_RSIDS:,}, research §3)")
    log(f"aliases stored {c['aliases']:,}, dropped as ambiguous {c['aliases_dropped']:,}; "
        f"study accessions missing from the studies file "
        f"{c['studies_missing_from_studies_file']:,} (counted as non-UKB)")
    log(f"release {release} (source: {release_source}); rule {RULE_TEXT}")
    off = abs(c["pairs"] - EXPECTED_PAIRS) / EXPECTED_PAIRS
    if off > WARN_FRACTION:
        log(f"WARNING: {c['pairs']:,} pairs differ from the measured {EXPECTED_PAIRS:,} "
            f"by {off:.1%} (more than {WARN_FRACTION:.0%}). The catalog releases about "
            "every two weeks, so a drift is expected; a large gap can also mean the "
            "UK Biobank reading changed (D18). This is reported, not corrected.")
    log(f"wrote {out_path} ({c['size_bytes']:,} bytes)")


# ─── CLI ─────────────────────────────────────────────────────────────────────
def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Build data/gwas.db (replicated GWAS Catalog associations).")
    ap.add_argument("--assoc", help="local associations zip (v1.0.2, ontology-annotated, "
                                    "full) or the TSV inside it")
    ap.add_argument("--studies", help=f"local {STUDIES_NAME} (has COHORT)")
    ap.add_argument("--efo-map", dest="efo_map", help=f"local {EFO_MAP_NAME}")
    ap.add_argument("--download", action="store_true",
                    help=f"download all three files from one dated release under "
                         f"{RELEASES_URL}/")
    ap.add_argument("--release", help="catalog release date YYYY-MM-DD (always wins; the "
                                      "only source for a local TSV input)")
    ap.add_argument("--out", help="output mirror (default: config.gwas_db_path())")
    ap.add_argument("--workdir", help="download directory (default: a temporary "
                                      "directory removed on exit)")
    try:
        args = ap.parse_args(argv)
    except SystemExit as e:
        return 0 if e.code in (0, None) else 2
    local = (args.assoc, args.studies, args.efo_map)
    try:
        if args.download and any(local):
            raise UsageError("--download takes no --assoc/--studies/--efo-map")
        if not args.download and not all(local):
            raise UsageError("give --download, or all of --assoc, --studies and "
                             "--efo-map")
        for p in local:
            if p and not os.path.isfile(p):
                raise UsageError(f"input file not found: {p}")
    except UsageError as e:
        ap.print_usage(sys.stderr)
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    out = args.out
    if not out:
        from mcp_server import config   # lazy: the module imports without the package
        out = config.gwas_db_path()
    out_dir = os.path.dirname(os.path.abspath(out))
    own_workdir = not args.workdir
    workdir = args.workdir or tempfile.mkdtemp(prefix="gwas-build-")
    log = lambda *a: print(*a, file=sys.stderr)  # noqa: E731
    try:
        os.makedirs(workdir, exist_ok=True)
        os.makedirs(out_dir, exist_ok=True)
        base, dir_date = None, None
        if args.download:
            base, dir_date = resolve_latest_dir(log)
            paths = []
            for name in (ASSOC_NAME, STUDIES_NAME, EFO_MAP_NAME):
                dest = os.path.join(workdir, name)
                log(f"downloading {base}/{name}")
                download(f"{base}/{name}", dest)
                paths.append(dest)
            assoc, studies, efo_map = paths
        else:
            assoc, studies, efo_map = local
        build_mirror(assoc, studies, efo_map, out, release=args.release,
                     release_dir_date=dir_date, source_url=base, log=log)
        return 0
    except BuildError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    except (OSError, EOFError, zlib.error, sqlite3.Error, UnicodeDecodeError,
            csv.Error, ValueError, KeyError, zipfile.BadZipFile) as e:
        print(f"ERROR: {type(e).__name__}: {e}", file=sys.stderr)
        return 1
    finally:
        if own_workdir:
            shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
