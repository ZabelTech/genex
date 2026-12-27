#!/usr/bin/env python3
"""Build data/clinvar.db, the catalog behind the `clinical_variants` tool
(specs/clinical-variants/spec.md Part 1), from the public ClinVar GRCh37 VCF and the
GenCC gene-disease export.

Kept: records whose aggregate germline classification (CLNSIG, first `|` segment) is made
only of Pathogenic / Likely_pathogenic and their `,_low_penetrance` forms (decisions D2),
on the primary contigs, with a real ALT (D3), not somatic-only (D9), with a known review
status (stars, research §3). 0-star rows are stored but never reported by the tool (D1).
GenCC rows at Moderate or stronger are stored for the catalog's genes (D4).

    build_clinvar.py (--vcf PATH | --download) (--gencc PATH | --download-gencc)
                     [--out data/clinvar.db] [--workdir DIR]

Exit codes (as build_pop_freq.py): 0 built, 1 runtime failure (download / md5 / gzip /
header / unknown review status / GenCC columns / zero rows kept), 2 usage or missing
input file. Builds into <out>.tmp and replaces <out> only on success, so a failed run
leaves an existing catalog untouched. Stdlib only; public data only; nothing from any
genome is read.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import gzip
import hashlib
import json
import os
import re
import shutil
import sqlite3
import sys
import tempfile
import urllib.request
import zlib
from collections.abc import Callable, Collection, Iterable, Mapping, Sequence
from typing import IO, Final, Literal, NamedTuple, TypedDict

VCF_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz"
GENCC_URL = ("https://search.thegencc.org/download/action/submissions-export-tsv"
             "?format=new")
SCHEMA_VERSION = "1"


class BuildError(Exception):
    """A runtime failure: exit 1, existing catalog untouched."""


class UsageError(Exception):
    """Bad arguments or a missing input file: exit 2."""


# Review status (germline, VCF underscore form) -> ClinVar stars (research §3). Any other
# string fails the build: the format changed, do not guess.
_STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "no_assertion_criteria_provided": 0,
    "no_classification_provided": 0,
    "no_classifications_from_unflagged_records": 0,
    "no_classification_for_the_single_variant": 0,
}
_KEEP_TERMS = frozenset({"Pathogenic", "Likely_pathogenic", "Pathogenic,_low_penetrance",
                         "Likely_pathogenic,_low_penetrance"})
_NONSOM_BITS = 1 | 4 | 8 | 16 | 32 | 64 | 128   # germline, inherited, ..., uniparental
_SOMATIC_BIT = 2
_REQUIRED_INFO = ("ALLELEID", "CLNSIG", "CLNREVSTAT", "CLNDN", "CLNDISDB", "GENEINFO",
                  "MC", "ORIGIN", "RS", "AF_ESP", "AF_EXAC", "AF_TGP")
_CONTIGS = {**{str(i): f"chr{i}" for i in range(1, 23)}, "X": "chrX", "Y": "chrY",
            "MT": "chrM"}
_MOI_MAP = {"Autosomal dominant": "AD", "Autosomal recessive": "AR",
            "Semidominant": "SD", "X-linked": "XL", "X-linked recessive": "XL",
            "X-linked dominant": "XL", "Mitochondrial": "MT", "Y-linked": "YL",
            "Digenic": "DG",
            # the titles the export actually uses (GenCC run of 2026-12, real-data build)
            "Y-linked inheritance": "YL", "Digenic inheritance": "DG"}
_UNSPECIFIED = frozenset({"not_provided", "not_specified"})
_STRENGTH_RANK = {"Moderate": 1, "Strong": 2, "Definitive": 3}
_GENCC_COLUMNS = ("gene_symbol", "disease_curie", "moi_title", "classification_title",
                  "submitted_run_date")
_DATE_RE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
_INFO_ID_RE = re.compile(r"^##INFO=<ID=([^,>]+)")
_BATCH = 50_000

_SCHEMA = """
CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE variants (id INTEGER PRIMARY KEY, chrom TEXT, pos INTEGER, ref TEXT,
    alt TEXT, variation_id INTEGER, allele_id INTEGER, rsid TEXT, sig_class TEXT,
    low_penetrance INTEGER, other_terms TEXT, review_status TEXT, stars INTEGER,
    consequence TEXT, origin INTEGER, af_exac REAL, af_tgp REAL, af_esp REAL);
CREATE TABLE variant_genes (variant_id INTEGER, ord INTEGER, symbol TEXT,
    gene_id INTEGER);
CREATE TABLE variant_conditions (variant_id INTEGER, ord INTEGER, name TEXT,
    mondo TEXT, medgen TEXT);
CREATE TABLE gencc (gene TEXT, mondo TEXT, moi TEXT, strength TEXT);
"""
_INDEXES = """
CREATE INDEX idx_cv_pos ON variants(chrom, pos);
CREATE INDEX idx_cv_vid ON variants(variation_id);
CREATE INDEX idx_cvg_vid ON variant_genes(variant_id);
CREATE INDEX idx_cvg_sym ON variant_genes(symbol);
CREATE INDEX idx_cvc_vid ON variant_conditions(variant_id);
CREATE INDEX idx_gencc_gene ON gencc(gene);
CREATE INDEX idx_gencc_gene_mondo ON gencc(gene, mondo);
"""


# ─── parsing helpers ─────────────────────────────────────────────────────────
_Info = str | Literal[True]
_Gene = tuple[str, int | None]
_Condition = tuple[str, str | None, str | None]
_GenccRow = tuple[str, str | None, str, str]


def read_header(fh: Iterable[str]) -> str:
    """Consume the header up to and including `#CHROM`; return the release date.
    BuildError on a missing / ill-formed `##fileDate`, a reference that is not GRCh37,
    or a missing INFO id the builder reads (named)."""
    date = reference = None
    info_ids = set()
    for line in fh:
        if line.startswith("##"):
            if line.startswith("##fileDate="):
                date = line[len("##fileDate="):].strip()
            elif line.startswith("##reference="):
                reference = line[len("##reference="):].strip()
            else:
                m = _INFO_ID_RE.match(line)
                if m:
                    info_ids.add(m.group(1))
            continue
        if line.startswith("#CHROM"):
            break
        raise BuildError("VCF header ended without a #CHROM line")
    else:
        raise BuildError("VCF has no #CHROM header line")
    if not date or not _DATE_RE.match(date):
        raise BuildError(f"VCF ##fileDate missing or not YYYY-MM-DD: {date!r}")
    if not reference or "GRCh37" not in reference:
        raise BuildError(f"VCF reference is not GRCh37: {reference!r}")
    missing = [i for i in _REQUIRED_INFO if i not in info_ids]
    if missing:
        raise BuildError(f"VCF header lacks INFO id(s) the builder reads: "
                         f"{', '.join(missing)}")
    return date


def parse_info(field: str) -> dict[str, _Info]:
    out: dict[str, _Info] = {}
    for part in field.split(";"):
        k, sep, v = part.partition("=")
        out[k] = v if sep else True
    return out


def classify(info: Mapping[str, _Info]) -> tuple[str, int, str | None] | None:
    """Rule 3 (D2) -> (sig_class, low_penetrance, other_terms) or None (dropped)."""
    sig = info.get("CLNSIG")
    if not sig or sig is True:
        return None
    segs = sig.split("|")
    terms = segs[0].split("/")
    if not all(t in _KEEP_TERMS for t in terms):
        return None
    low = any("low_penetrance" in t for t in terms)
    bases = {"P" if t.startswith("Pathogenic") else "LP" for t in terms}
    sig_class = "P/LP" if len(bases) == 2 else bases.pop()
    other = "|".join(s for s in segs[1:] if s) or None
    return sig_class, int(low), other


def stars_for(revstat: _Info | None) -> int:
    """Rule 5. BuildError naming an unknown review-status string."""
    if not isinstance(revstat, str) or revstat not in _STARS:
        raise BuildError(f"unknown ClinVar review status {revstat!r}; update the star "
                         "map (research §3) rather than guess")
    return _STARS[revstat]


def parse_origin(origin: _Info | None) -> int | None:
    if origin is None or origin is True or origin == "":
        return None
    try:
        return int(origin)
    except ValueError:
        raise BuildError(f"unparsable ORIGIN value {origin!r}") from None


def origin_is_somatic_only(origin: int | None) -> bool:
    """Rule 4 (D9): somatic bit set and no germline-type bit. Absent -> kept."""
    return origin is not None and bool(origin & _SOMATIC_BIT) and not (origin & _NONSOM_BITS)


def parse_genes(geneinfo: _Info | None) -> list[_Gene]:
    """GENEINFO `SYM:id|SYM:id` -> [(symbol, gene_id|None)] in file order."""
    out: list[_Gene] = []
    if not geneinfo or geneinfo is True:
        return out
    for part in geneinfo.split("|"):
        sym, _, gid = part.partition(":")
        if sym:
            out.append((sym, int(gid) if gid.isdigit() else None))
    return out


def _disdb_ids(entry: str) -> tuple[str | None, str | None]:
    mondo = medgen = None
    for pair in entry.split(","):
        db, _, ident = pair.partition(":")
        if db == "MONDO" and mondo is None and ident:
            mondo = ident if ident.startswith("MONDO:") else f"MONDO:{ident}"
        elif db == "MedGen" and medgen is None and ident:
            medgen = f"MedGen:{ident}"
    return mondo, medgen


def parse_conditions(clndn: _Info | None, clndisdb: _Info | None) -> list[_Condition]:
    """CLNDN / CLNDISDB are `|`-separated and index-aligned. Ids are attached only when
    the counts are equal (never mis-aligned ids). -> [(name, mondo, medgen)]."""
    if not clndn or clndn is True:
        return []
    names = clndn.split("|")
    dbs = clndisdb.split("|") if clndisdb and clndisdb is not True else []
    aligned = len(dbs) == len(names)
    out = []
    for i, n in enumerate(names):
        mondo, medgen = _disdb_ids(dbs[i]) if aligned else (None, None)
        # `not_provided` / `not_specified` are stored as is; the tool renders them.
        out.append((n if n in _UNSPECIFIED else n.replace("_", " "), mondo, medgen))
    return out


def consequence_names(mc: _Info | None) -> str | None:
    """MC `SO:x|name,SO:y|name` -> comma-joined unique names in file order, or None."""
    if not mc or mc is True:
        return None
    seen = []
    for item in mc.split(","):
        name = item.partition("|")[2]
        if name and name not in seen:
            seen.append(name)
    return ",".join(seen) or None


def parse_af(v: _Info | None) -> float | None:
    if v is None or v is True or v in ("", "."):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def iter_vcf(path: str) -> IO[str]:
    """Open a `.gz` (streamed, never fully decompressed) or a plain-text VCF."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


# ─── GenCC ───────────────────────────────────────────────────────────────────
def load_gencc(
    path: str | os.PathLike[str], gene_symbols: Collection[str],
) -> tuple[list[_GenccRow], str | None, int]:
    """-> (rows [(gene, mondo, moi, strength)], run_date, genes_covered). Keeps only
    Moderate/Strong/Definitive (D4); drops MOI `Unknown`; an unrecognised MOI title on a
    kept-strength row is a BuildError (ignored on other rows)."""
    csv.field_size_limit(sys.maxsize)
    best: dict[tuple[str, str | None, str], str] = {}
    run_date = None
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in _GENCC_COLUMNS if c not in (rd.fieldnames or [])]
        if missing:
            raise BuildError(f"GenCC file lacks column(s): {', '.join(missing)}")
        for r in rd:
            d = (r.get("submitted_run_date") or "").strip()
            if d and (run_date is None or d > run_date):
                run_date = d
            strength = (r.get("classification_title") or "").strip()
            if strength not in _STRENGTH_RANK:
                continue
            title = (r.get("moi_title") or "").strip()
            if title == "Unknown":
                continue
            if title not in _MOI_MAP:
                raise BuildError(f"unrecognised GenCC MOI title {title!r} on a "
                                 f"{strength} row; update the MOI map")
            gene = (r.get("gene_symbol") or "").strip()
            if gene not in gene_symbols:
                continue
            curie = (r.get("disease_curie") or "").strip()
            key = (gene, curie if curie.startswith("MONDO:") else None, _MOI_MAP[title])
            if _STRENGTH_RANK[strength] > _STRENGTH_RANK.get(best.get(key, ""), 0):
                best[key] = strength
    # Unmapped diseases retain a NULL MONDO id alongside mapped rows for one gene.
    rows = sorted(((g, m, moi, s) for (g, m, moi), s in best.items()),
                  key=lambda r: (r[0], r[1] or "", r[2]))
    return rows, run_date, len({r[0] for r in rows})


# ─── build ───────────────────────────────────────────────────────────────────
class _Variant(NamedTuple):
    id: int
    chrom: str
    pos: int
    ref: str
    alt: str
    variation_id: int
    allele_id: int
    rsid: str | None
    sig_class: str
    low_penetrance: int
    other_terms: str | None
    review_status: str
    stars: int
    consequence: str | None
    origin: int | None
    af_exac: float | None
    af_tgp: float | None
    af_esp: float | None


class _SelectionCounts(TypedDict):
    records_read: int
    kept: int
    dropped_contig: int
    dropped_ref_is_variant: int
    dropped_significance: int
    dropped_somatic: int
    ref_is_variant_records: int


class _CatalogCounts(_SelectionCounts):
    release: str
    by_sig_class: dict[str, int]
    by_stars: dict[int, int]
    gencc_rows: int
    gencc_run_date: str | None
    catalog_genes: int
    genes_with_gencc: int


class BuildCounts(_CatalogCounts):
    size_bytes: int


_DROP_KEYS: Final = ("dropped_contig", "dropped_ref_is_variant", "dropped_significance",
                     "dropped_somatic")


def _remove(path: str) -> None:
    try:
        os.remove(path)
    except FileNotFoundError:
        pass


def build_catalog(vcf_path: str, gencc_path: str, out_path: str,
                  source_name: str | None = None, log: Callable[[str], None] = print,
                  built_at: str | None = None) -> BuildCounts:
    """Build the catalog into <out>.tmp and atomically replace <out> on success.
    `built_at` (ISO-8601 UTC) defaults to the wall clock; tests pin it. -> counts."""
    tmp = out_path + ".tmp"
    _remove(tmp)
    try:
        counts = _build_into(vcf_path, gencc_path, tmp, source_name, built_at)
        os.replace(tmp, out_path)
    except BaseException:
        _remove(tmp)
        raise
    result: BuildCounts = {**counts, "size_bytes": os.path.getsize(out_path)}
    _report(result, out_path, log)
    return result


def _select_record(line: str, c: _SelectionCounts) -> tuple[_Variant, dict[str, _Info]] | None:
    """Apply the five VCF rules in order, accounting for each drop exactly once."""
    vid = c["kept"] + 1
    f = line.rstrip("\r\n").split("\t")
    if len(f) < 8:
        raise BuildError(f"malformed VCF record (fewer than 8 columns) at "
                         f"record {c['records_read']}")
    chrom = _CONTIGS.get(f[0])
    if chrom is None:                                        # rule 1
        c["dropped_contig"] += 1
        return None
    ref_is_variant = f[4] == "."                             # rule 2
    if ref_is_variant:
        c["dropped_ref_is_variant"] += 1
    if "athogenic" not in f[7]:     # cheap pre-check: rule 3 drops it anyway
        if not ref_is_variant:
            c["dropped_significance"] += 1
        return None
    info = parse_info(f[7])
    cls = classify(info)                                     # rule 3
    if cls is None:
        if not ref_is_variant:
            c["dropped_significance"] += 1
        return None
    origin = parse_origin(info.get("ORIGIN"))
    if origin_is_somatic_only(origin):                       # rule 4
        if not ref_is_variant:
            c["dropped_somatic"] += 1
        return None
    revstat = info.get("CLNREVSTAT")
    if ref_is_variant:          # counter only; never stored, never an error
        if revstat in _STARS:
            c["ref_is_variant_records"] += 1
        return None
    stars = stars_for(revstat)                               # rule 5
    assert isinstance(revstat, str)  # stars_for rejects missing and flag values
    sig_class, low, other = cls
    rs = info.get("RS")
    rsid = (f"rs{rs.split('|')[0]}"
            if isinstance(rs, str) and rs.split("|")[0].isdigit() else None)
    variant = _Variant(vid, chrom, int(f[1]), f[3].upper(), f[4].upper(),
                       int(f[2]), int(info["ALLELEID"]), rsid, sig_class, low,
                       other, revstat.replace("_", " "), stars,
                       consequence_names(info.get("MC")), origin,
                       parse_af(info.get("AF_EXAC")), parse_af(info.get("AF_TGP")),
                       parse_af(info.get("AF_ESP")))
    return variant, info


def _build_into(vcf_path: str, gencc_path: str, tmp: str, source_name: str | None,
                built_at: str | None) -> _CatalogCounts:
    c: _SelectionCounts = {
        "records_read": 0, "kept": 0, "dropped_contig": 0, "dropped_ref_is_variant": 0,
        "dropped_significance": 0, "dropped_somatic": 0, "ref_is_variant_records": 0,
    }
    by_sig: dict[str, int] = {}
    by_stars = {s: 0 for s in range(5)}
    conn = sqlite3.connect(tmp)
    try:
        conn.execute("PRAGMA journal_mode=OFF")
        conn.execute("PRAGMA synchronous=OFF")
        conn.executescript(_SCHEMA)
        vrows: list[_Variant] = []
        grows: list[tuple[int, int, str, int | None]] = []
        crows: list[tuple[int, int, str, str | None, str | None]] = []

        def flush() -> None:
            conn.executemany("INSERT INTO variants VALUES "
                             "(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", vrows)
            conn.executemany("INSERT INTO variant_genes VALUES (?,?,?,?)", grows)
            conn.executemany("INSERT INTO variant_conditions VALUES (?,?,?,?,?)", crows)
            vrows.clear()
            grows.clear()
            crows.clear()

        with iter_vcf(vcf_path) as fh:
            release = read_header(fh)
            for line in fh:
                if not line.strip():
                    continue
                c["records_read"] += 1
                kept = _select_record(line, c)
                if kept is None:
                    continue
                variant, info = kept
                vid = variant.id
                vrows.append(variant)
                for i, (sym, gid) in enumerate(parse_genes(info.get("GENEINFO"))):
                    grows.append((vid, i, sym, gid))
                for i, (name, mondo, medgen) in enumerate(
                        parse_conditions(info.get("CLNDN"), info.get("CLNDISDB"))):
                    crows.append((vid, i, name, mondo, medgen))
                c["kept"] += 1
                by_sig[variant.sig_class] = by_sig.get(variant.sig_class, 0) + 1
                by_stars[variant.stars] += 1
                if len(vrows) >= _BATCH:
                    flush()
        flush()
        if c["kept"] == 0:
            raise BuildError("zero records kept; refusing to write an empty catalog")
        genes = set()
        for (symbol,) in conn.execute("SELECT DISTINCT symbol FROM variant_genes"):
            if not isinstance(symbol, str):
                raise BuildError("invalid gene symbol in variant_genes")
            genes.add(symbol)
        gencc_rows, run_date, covered = load_gencc(gencc_path, genes)
        conn.executemany("INSERT INTO gencc VALUES (?,?,?,?)", gencc_rows)
        conn.executescript(_INDEXES)
        built = built_at or datetime.datetime.now(datetime.timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ")
        meta = {"clinvar_release": release,
                "source_file": source_name or os.path.basename(vcf_path),
                "built_at": built, "schema_version": SCHEMA_VERSION,
                "gencc_run_date": run_date,
                "ref_is_variant_records": str(c["ref_is_variant_records"]),
                "n_variants": str(c["kept"]), "n_by_stars": json.dumps(by_stars),
                "n_by_sig_class": json.dumps(by_sig, sort_keys=True),
                "records_read": str(c["records_read"]),
                "gencc_rows": str(len(gencc_rows))}
        for k in _DROP_KEYS:
            meta[k] = str(c[k])
        conn.executemany("INSERT INTO meta VALUES (?,?)", sorted(meta.items()))
        conn.commit()
    finally:
        conn.close()
    return {**c, "release": release, "by_sig_class": by_sig, "by_stars": by_stars,
            "gencc_rows": len(gencc_rows), "gencc_run_date": run_date,
            "catalog_genes": len(genes), "genes_with_gencc": covered}


def _report(c: BuildCounts, out_path: str, log: Callable[[str], None]) -> None:
    log(f"ClinVar release {c['release']}")
    log(f"records read {c['records_read']:,}; kept {c['kept']:,}")
    for k in _DROP_KEYS:
        log(f"  {k}: {c[k]:,}")
    log(f"  ref-is-variant records that would otherwise be kept: "
        f"{c['ref_is_variant_records']:,}")
    log("by significance: " + ", ".join(f"{k} {v:,}" for k, v in
                                        sorted(c["by_sig_class"].items())))
    log("by stars: " + ", ".join(f"{k}* {v:,}" for k, v in sorted(c["by_stars"].items())))
    log(f"GenCC rows kept {c['gencc_rows']:,} (run {c['gencc_run_date']}); "
        f"{c['genes_with_gencc']:,} of {c['catalog_genes']:,} catalog genes have GenCC data")
    log(f"wrote {out_path} ({c['size_bytes']:,} bytes)")


# ─── downloads and md5 ───────────────────────────────────────────────────────
def download(url: str, dest: str) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": "genoscope-build/1"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as out:
        shutil.copyfileobj(resp, out, 1 << 20)


def file_md5(path: str) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_md5(path: str, md5_path: str) -> None:
    with open(md5_path, encoding="utf-8", errors="replace") as fh:
        parts = fh.read().split()
    want = parts[0].lower() if parts else ""
    got = file_md5(path)
    if want != got:
        raise BuildError(f"md5 mismatch for {os.path.basename(path)}: expected "
                         f"{want or '(empty .md5)'}, got {got}")


# ─── CLI ─────────────────────────────────────────────────────────────────────
def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Build data/clinvar.db (ClinVar P/LP + GenCC) for clinical_variants.")
    ap.add_argument("--vcf", help="local clinvar*.vcf.gz (GRCh37)")
    ap.add_argument("--download", action="store_true",
                    help=f"download the current VCF and its .md5 from {VCF_URL}")
    ap.add_argument("--gencc", help="local GenCC submissions TSV (new format)")
    ap.add_argument("--download-gencc", action="store_true",
                    help="download the GenCC submissions export")
    ap.add_argument("--out", help="output catalog (default: config.clinvar_db_path())")
    ap.add_argument("--workdir", help="download directory (default: a temporary "
                    "directory removed on exit)")
    try:
        args = ap.parse_args(argv)
    except SystemExit as e:
        return 0 if e.code in (0, None) else 2
    try:
        if bool(args.vcf) == bool(args.download):
            raise UsageError("give exactly one of --vcf PATH or --download")
        if bool(args.gencc) == bool(args.download_gencc):
            raise UsageError("give exactly one of --gencc PATH or --download-gencc")
        for p in (args.vcf, args.gencc):
            if p and not os.path.isfile(p):
                raise UsageError(f"input file not found: {p}")
    except UsageError as e:
        ap.print_usage(sys.stderr)
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    out = args.out
    if not out:
        from mcp_server import config   # lazy: the module imports without the package
        out = config.clinvar_db_path()
    out_dir = os.path.dirname(os.path.abspath(out))
    own_workdir = not args.workdir
    workdir = args.workdir or tempfile.mkdtemp(prefix="clinvar-build-")
    try:
        os.makedirs(workdir, exist_ok=True)
        os.makedirs(out_dir, exist_ok=True)
        if args.download:
            vcf = os.path.join(workdir, os.path.basename(VCF_URL))
            print(f"downloading {VCF_URL}", file=sys.stderr)
            download(VCF_URL, vcf)
            download(VCF_URL + ".md5", vcf + ".md5")
            check_md5(vcf, vcf + ".md5")
            print("md5 ok", file=sys.stderr)
        else:
            vcf = args.vcf
            if os.path.isfile(vcf + ".md5"):
                check_md5(vcf, vcf + ".md5")
                print("md5 ok", file=sys.stderr)
        if args.download_gencc:
            gencc = os.path.join(workdir, "gencc-submissions.tsv")
            print(f"downloading {GENCC_URL}", file=sys.stderr)
            download(GENCC_URL, gencc)
        else:
            gencc = args.gencc
        build_catalog(vcf, gencc, out, source_name=os.path.basename(vcf))
        return 0
    except BuildError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    except (OSError, EOFError, zlib.error, sqlite3.Error, UnicodeDecodeError,
            csv.Error, ValueError, KeyError) as e:
        print(f"ERROR: {type(e).__name__}: {e}", file=sys.stderr)
        return 1
    finally:
        if own_workdir:
            shutil.rmtree(workdir, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
