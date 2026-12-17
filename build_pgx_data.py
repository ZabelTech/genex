#!/usr/bin/env python3
"""Build mcp_server/pgx_panel.json, the pharmacogenomics reference bundle
(specs/pharmacogenomics/spec.md "Build script").

Development-time only: the server never runs this and never calls an outside service.
Sources (D1): the CPIC REST API (allele definitions, allele function and activity value,
function-pair / activity-score -> phenotype lookup, gene-drug pairs with CPIC level and
guideline URL, per-phenotype classification word only) and PharmCAT's
pharmcat_positions_<ver>.vcf (normalised GRCh38 REF/ALT). Every defining site is lifted to
GRCh37 with the UCSC hg38ToHg19 chain (pyliftover) and its reference base checked against
GRCh37 sequence (a local FASTA via samtools, else the public Ensembl GRCh37 endpoint).

    build_pgx_data.py [--download-dir DIR] [--date-accessed YYYY-MM-DD] [--fasta PATH]
                      [--pharmcat-positions PATH] [--chain PATH] [--output PATH]

Exit codes: 0 success, 1 runtime failure (network, source shape, verification), 2 usage.
Idempotent: with a warm cache and the same --date-accessed the output is byte-identical.
"""
from __future__ import annotations

import argparse
import datetime
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
from decimal import Decimal

from mcp_server import config
from mcp_server.pgx import (SINGLE_VARIANT_GENES, SUPPORTED_DIPLOTYPE_GENES,
                            SUPPORTED_GENES, canonical_score, function_key, is_numeric,
                            trim_min)

REPO = os.path.dirname(os.path.abspath(__file__))
DEFAULT_OUTPUT = os.path.join(REPO, "mcp_server", "pgx_panel.json")
CPIC_API = "https://api.cpicpgx.org/v1/"
CPIC_RELEASE_URL = "https://api.github.com/repos/cpicpgx/cpic-data/releases/latest"
PHARMCAT_VERSION = "3.4.0"
PHARMCAT_POSITIONS_SIZE = 64934
PHARMCAT_URL = ("https://github.com/PharmGKB/PharmCAT/releases/download/v{v}/"
                "pharmcat_positions_{v}.vcf")
CHAIN_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"
ENSEMBL_URL = "https://grch37.rest.ensembl.org/sequence/region/human"
USER_AGENT = "pgx-panel-build/1.0 (python-urllib)"
SCHEMA_VERSION = 1
LEVELS = ("A", "A/B", "B")
INDEL_JOIN_WINDOW = 20      # bp between PharmCAT's left-aligned anchor and CPIC's HGVS position
ENSEMBL_BATCH = 50

SINGLE_VARIANT_SITES = {"VKORC1": "rs9923231", "ABCG2": "rs2231142", "CYP4F2": "rs2108622"}
REPEAT_RSIDS = {"rs3064744", "rs746071566"}   # short tandem repeats: always low confidence
# D16 core list: the build fails if any of these is not a matchable allele in the output.
# Names are CPIC's, copied from the API response (allele / allele_definition `name`).
CORE_ALLELES = (
    ("CYP2C19", "*2"), ("CYP2C19", "*3"), ("CYP2C19", "*17"),
    ("CYP2C9", "*2"), ("CYP2C9", "*3"),
    ("TPMT", "*2"), ("TPMT", "*3A"), ("TPMT", "*3B"), ("TPMT", "*3C"),
    ("NUDT15", "*3"),
    ("SLCO1B1", "*5"), ("SLCO1B1", "*15"),
    ("CYP3A5", "*3"), ("CYP3A5", "*6"), ("CYP3A5", "*7"),
    ("DPYD", "c.1129-5923C>G, c.1236G>A (HapB3)"), ("DPYD", "c.1905+1G>A (*2A)"),
    ("DPYD", "c.1679T>G (*13)"), ("DPYD", "c.2846A>T"),
    ("UGT1A1", "*28"), ("UGT1A1", "*6"),
)
# D24: the only sites where the GRCh37 reference base may itself be a star-allele base.
# Any other site whose GRCh37 base differs from the GRCh38 REF fails the build (exit 1):
# silently accepting one would flip a gene's call for everyone.
INVERTED_ALLOWED = {("CYP2C19", "rs3758581"), ("CYP3A5", "rs776746"), ("DPYD", "rs1801265")}
# PharmCAT's `DataManager.fixCyp2c19` ("Copy any missing alleles from *1 from *38") makes
# CYP2C19 *1 a dense definition row, so it scores at every position. Matching is unchanged
# (a blank already defaults to the reference row); only the match score differs.
PHARMCAT_DENSE_SCORE = (("CYP2C19", "*1"),)
LICENCE_NOTE = ("Derived from CPIC data (attribution: CPIC, ClinPGx); licence position and "
                "versions in mcp_server/PGX_DATA.md.")
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG",
         "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG",
         "N": "ACGT"}
_SKEW_REASON = "defining site absent from PharmCAT positions {v}"


class BuildError(Exception):
    """A runtime failure (exit 1) with a message naming the cause."""


# ─── fetching (throttled, cached) ────────────────────────────────────────────
class Fetcher:
    def __init__(self, ddir: str, min_interval: float = 0.5, opener=None):
        self.cache = os.path.join(ddir, "cache")
        os.makedirs(self.cache, exist_ok=True)
        self.min_interval = min_interval
        self.opener = opener or urllib.request.urlopen
        self._last = 0.0
        self.network_calls = 0

    def get(self, url: str, name: str, data: bytes | None = None,
            headers: dict | None = None) -> bytes:
        path = os.path.join(self.cache, name)
        if os.path.exists(path):
            with open(path, "rb") as fh:
                return fh.read()
        body = None
        for attempt in range(4):
            wait = self.min_interval - (time.monotonic() - self._last)
            if wait > 0:
                time.sleep(wait)
            self._last = time.monotonic()
            req = urllib.request.Request(url, data=data, headers={"User-Agent": USER_AGENT,
                                                                   **(headers or {})})
            try:
                self.network_calls += 1
                with self.opener(req, timeout=120) as resp:
                    body = resp.read()
                break
            except urllib.error.HTTPError as e:
                if e.code not in (429, 500, 502, 503, 504) or attempt == 3:
                    raise BuildError(f"HTTP {e.code} fetching {url}")
            except (urllib.error.URLError, TimeoutError, OSError) as e:
                if attempt == 3:
                    raise BuildError(f"network error fetching {url}: {e}")
            time.sleep(2 ** attempt)
        tmp = path + ".part"
        with open(tmp, "wb") as fh:
            fh.write(body)
        os.replace(tmp, path)
        return body

    def json(self, url: str, name: str):
        try:
            return json.loads(self.get(url, name))
        except ValueError:
            raise BuildError(f"{url} did not return JSON")


def cpic_url(endpoint: str, query: str) -> str:
    return CPIC_API + endpoint + "?" + query


def fetch_cpic(f: Fetcher) -> dict:
    genes = ",".join(SUPPORTED_GENES)
    out = {
        "gene": f.json(cpic_url("gene", f"symbol=in.({genes})"), "cpic_gene.json"),
        "definitions": f.json(cpic_url(
            "allele_definition", f"genesymbol=in.({genes})&select=*,"
            "allele_location_value(*,sequence_location(*))"), "cpic_allele_definition.json"),
        "alleles": f.json(cpic_url(
            "allele", f"genesymbol=in.({genes})&select=genesymbol,name,"
            "clinicalfunctionalstatus,activityvalue,frequency"), "cpic_allele.json"),
        "gene_results": f.json(cpic_url(
            "gene_result", f"genesymbol=in.({genes})&select=genesymbol,result,activityscore,"
            "gene_result_lookup(function1,function2,lookupkey,totalactivityscore)"),
            "cpic_gene_result.json"),
        "pairs": f.json(cpic_url("pair_view", f"genesymbol=in.({genes})"), "cpic_pair_view.json"),
        "recommendations": f.json(cpic_url(
            "recommendation_view", "select=drugname,lookupkey,classification,population,"
            "drugrecommendation,implications"),
            "cpic_recommendation_view.json"),
        "release": f.json(CPIC_RELEASE_URL, "cpic_release_latest.json"),
    }
    for k, v in out.items():
        if k != "release" and not isinstance(v, list):
            raise BuildError(f"CPIC {k} response is not a list: {str(v)[:200]}")
    if not isinstance(out["release"], dict) or not out["release"].get("tag_name"):
        raise BuildError("cpic-data latest release has no tag_name")
    return out


# ─── PharmCAT positions ──────────────────────────────────────────────────────
def pharmcat_version_of(path: str, header_lines) -> str | None:
    m = re.search(r"pharmcat_positions_(\d[\w.\-]*?)\.vcf(?:\.b?gz)?$", os.path.basename(path))
    if m:
        return m.group(1)
    for line in header_lines:
        m = re.match(r"##.*PharmCAT.*?version[=: ]+v?([\w.\-]+)", line, re.I)
        if m:
            return m.group(1)
    return None


def read_positions(path: str) -> tuple[list[str], list[dict]]:
    opener = gzip.open if path.endswith((".gz", ".bgz")) else open
    header, rows = [], []
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line.rstrip("\n"))
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
            rows.append({"chrom": f[0], "pos": int(f[1]), "id": f[2] if f[2] != "." else None,
                         "ref": f[3].upper(), "alts": [a.upper() for a in f[4].split(",")],
                         "gene": info.get("PX")})
    return header, rows


def _is_indel_row(r) -> bool:
    return len(r["ref"]) != 1 or any(len(a) != 1 for a in r["alts"])


def join_site(cpic_pos: int, hgvs: str, rows: list[dict]) -> dict | None:
    """Positions-VCF row for a CPIC GRCh38 site. SNVs join on the exact position. CPIC
    gives an indel/repeat at its 3'-shifted HGVS position while the VCF is left-aligned
    with an anchor base, so a non-SNV joins to the unique same-gene indel row whose
    anchor lies at most INDEL_JOIN_WINDOW bp upstream. None if nothing joins; BuildError
    if the join is ambiguous."""
    if re.search(r"\d[ACGT]>[ACGT]$", hgvs or ""):
        hit = [r for r in rows if r["pos"] == cpic_pos and not _is_indel_row(r)]
    else:
        hit = [r for r in rows if _is_indel_row(r)
               and 0 <= cpic_pos - r["pos"] <= INDEL_JOIN_WINDOW]
    if len(hit) > 1:
        raise BuildError(f"ambiguous join for GRCh38 position {cpic_pos} ({hgvs})")
    return hit[0] if hit else None


# ─── allele-string mapping ───────────────────────────────────────────────────
def _block(longer: str, shorter: str) -> str | None:
    d = len(longer) - len(shorter)
    for i in range(len(longer) - d + 1):
        if longer[:i] + longer[i + d:] == shorter:
            return longer[i:i + d]
    return None


def _rot_eq(a: str, b: str) -> bool:
    return len(a) == len(b) and b in a + a


def expand_iupac(code: str) -> str:
    """IUPAC code -> sorted `|`-joined bases (`R` -> `A|G`); a plain base to itself."""
    if code not in IUPAC:
        raise BuildError(f"unknown IUPAC code {code!r}")
    return "|".join(sorted(IUPAC[code]))


def map_allele_string(s: str, ref_value: str, ref: str, alts: list[str], where: str) -> str:
    """Map a CPIC variantallele string at one site to the VCF allele (or `|` wildcard
    set) it denotes, using only the CPIC reference value and the positions-VCF REF/ALTs.
    Rules (spec "Indel/repeat mapping", adapted to real CPIC wording): reference value;
    'X or Y'; del[bases]; ins/dup[bases]; repeat count X(n); literal VCF allele; literal
    insertion/deletion relative to the reference value. Inserted/deleted blocks are
    compared up to rotation because CPIC writes them 3'-shifted. Zero or several matches
    is a BuildError naming the site and string."""
    pool = [ref] + list(alts)
    s = s.strip()
    if s == ref_value:
        return ref
    if " or " in s:
        parts = {map_allele_string(p, ref_value, ref, alts, where) for p in s.split(" or ")}
        return "|".join(sorted({x for p in parts for x in p.split("|")}))

    def unique(cands, why):
        cands = list(dict.fromkeys(cands))
        if len(cands) != 1:
            raise BuildError(f"{where}: CPIC allele {s!r} maps to {len(cands)} VCF alleles "
                             f"({why}; REF {ref}, ALT {','.join(alts)})")
        return cands[0]

    if len(ref) == 1 and all(len(a) == 1 for a in alts) and len(s) == 1:   # SNV
        exp = expand_iupac(s)
        if not set(exp.split("|")) <= set(pool):
            raise BuildError(f"{where}: CPIC allele {s!r} uses a base absent from the "
                             f"positions VCF ({ref}>{','.join(alts)})")
        return exp
    m = re.fullmatch(r"del([ACGT]*)", s)
    if m:
        bases = m.group(1)
        return unique([a for a in alts if len(a) < len(ref)
                       and (not bases or _rot_eq(_block(ref, a) or "", bases))], "deletion")
    m = re.fullmatch(r"(?:ins|dup)([ACGT]*)", s)
    if m:
        bases = m.group(1)
        return unique([a for a in alts if len(a) > len(ref)
                       and (not bases or _rot_eq(_block(a, ref) or "", bases))], "insertion")
    m = re.fullmatch(r"([ACGT]+)\((\d+)\)", s)
    if m:
        unit, n = m.group(1), int(m.group(2))
        mr = re.fullmatch(r"([ACGT]+)\((\d+)\)", ref_value)
        if not mr or mr.group(1) != unit:
            raise BuildError(f"{where}: repeat {s!r} has no matching reference count "
                             f"({ref_value!r})")
        target = len(ref) + (n - int(mr.group(2))) * len(unit)

        def same_repeat(x):
            if x == ref:
                return True
            lo, sh = (x, ref) if len(x) > len(ref) else (ref, x)
            b = _block(lo, sh)
            k = len(b or "") // len(unit)
            return b is not None and len(b) % len(unit) == 0 and _rot_eq(b, unit * k)
        return unique([x for x in pool if len(x) == target and same_repeat(x)], "repeat count")
    if s in pool:
        return s
    if re.fullmatch(r"[ACGT]+", s) and re.fullmatch(r"[ACGT]+", ref_value) \
            and len(s) != len(ref_value):
        lo, sh = (s, ref_value) if len(s) > len(ref_value) else (ref_value, s)
        b = _block(lo, sh)
        if b is not None:
            ins = len(s) > len(ref_value)
            return unique([a for a in alts if (len(a) > len(ref)) == ins
                           and _rot_eq((_block(a, ref) if ins else _block(ref, a)) or "", b)],
                          "literal insertion/deletion")
    raise BuildError(f"{where}: CPIC allele {s!r} matches no rule (REF {ref}, ALT "
                     f"{','.join(alts)})")


# ─── lift and verify ─────────────────────────────────────────────────────────
def lift_record(convert, chrom38: str, pos38: int, length: int) -> tuple[str, int]:
    """Lift a 1-based GRCh38 site of `length` reference bases with `convert` (pyliftover's
    convert_coordinate: 0-based in, list of (chrom, pos0, strand, score) out). Must map
    1:1 to the plus strand, and the last base must stay contiguous with the first.
    -> (bare chrom, 1-based pos37)."""
    res = convert(chrom38, pos38 - 1)
    if not res or len(res) != 1:
        raise BuildError(f"{chrom38}:{pos38} does not lift 1:1 to GRCh37 ({res!r})")
    c, p0, strand = res[0][0], res[0][1], res[0][2]
    if strand != "+":
        raise BuildError(f"{chrom38}:{pos38} lifts to the minus strand")
    if length > 1:
        end = convert(chrom38, pos38 - 1 + length - 1)
        if not end or len(end) != 1 or end[0][0] != c or end[0][2] != "+" \
                or end[0][1] != p0 + length - 1:
            raise BuildError(f"{chrom38}:{pos38} (length {length}) does not lift contiguously")
    return (c[3:] if c.startswith("chr") else c), p0 + 1


def verify_site(ref38: str, seq37: str, used: set, allow_inverted: bool = True):
    """-> (ref37, inverted). Equal bases: verified. A differing SNV base that some allele
    definition uses, at a site on the D24 allow-list: inverted (the GRCh37 reference base is
    itself a star-allele base). Anything else fails: an indel mismatch, a differing base no
    definition uses, and - the trap D24 closes - a differing base that happens to equal a
    defined ALT at a site not known to be inverted (that is a lifting or strand error, and
    accepting it would silently flip the gene's call for every genome)."""
    seq37 = (seq37 or "").upper()
    if seq37 == ref38:
        return seq37, False
    if not allow_inverted:
        raise BuildError(f"GRCh37 sequence {seq37!r} does not match GRCh38 REF {ref38!r}; this "
                         "site is not on the allow-list of reference-is-variant sites, so the "
                         "difference is treated as a lifting or strand error")
    if len(ref38) == 1 and len(seq37) == 1 and seq37 in used:
        return seq37, True
    raise BuildError(f"GRCh37 sequence {seq37!r} does not match GRCh38 REF {ref38!r} and is "
                     "not an allele base used by any definition")


def read_fasta_ref(path: str, chrom: str, pos: int, length: int) -> str:
    """Reference bases at chrom:pos..pos+length-1 from an indexed FASTA via samtools."""
    if not shutil.which("samtools"):
        raise BuildError("samtools not found on PATH (needed for --fasta)")
    r = subprocess.run(["samtools", "faidx", path, f"{chrom}:{pos}-{pos + length - 1}"],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise BuildError(f"samtools faidx failed for {chrom}:{pos}: {r.stderr.strip()}")
    seq = "".join(l.strip() for l in r.stdout.splitlines() if not l.startswith(">")).upper()
    if len(seq) != length:
        raise BuildError(f"samtools faidx returned {len(seq)} bases for {chrom}:{pos} "
                         f"(expected {length}); unknown contig?")
    return seq


def ensembl_sequences(f: Fetcher, regions: list[tuple[str, int, int]]) -> dict:
    """{(chrom, start, end): seq} from the Ensembl GRCh37 REST endpoint, batched (POST,
    ENSEMBL_BATCH regions per request), each batch cached in the download dir."""
    out = {}
    todo = sorted(set(regions), key=lambda r: (r[0], r[1], r[2]))
    for i in range(0, len(todo), ENSEMBL_BATCH):
        batch = todo[i:i + ENSEMBL_BATCH]
        keys = [f"{c}:{s}..{e}:1" for c, s, e in batch]
        name = ("ensembl37_" + hashlib.sha1("\n".join(keys).encode()).hexdigest()[:16]
                + ".json")
        body = json.dumps({"regions": keys}).encode()
        data = json.loads(f.get(ENSEMBL_URL, name, data=body,
                                headers={"Content-Type": "application/json",
                                         "Accept": "application/json"}))
        got = {}
        for d in data:
            m = re.match(r"chromosome:GRCh37:([^:]+):(\d+):(\d+):1", d.get("id", ""))
            if m:
                got[(m.group(1), int(m.group(2)), int(m.group(3)))] = d.get("seq", "").upper()
        for r in batch:
            if r not in got:
                raise BuildError(f"Ensembl GRCh37 returned no sequence for {r}")
            out[r] = got[r]
    return out


# ─── bundle assembly ─────────────────────────────────────────────────────────
def gene_notes(cpic_gene: dict) -> dict:
    """Notes copied verbatim from CPIC's gene record: `notesondiplotype` becomes DPYD's
    `phase_note` and every other gene's `diplotype_note`. Written only when non-empty."""
    note = (cpic_gene.get("notesondiplotype") or "").strip()
    if not note:
        return {}
    return {"phase_note": note} if cpic_gene.get("symbol") == "DPYD" else {"diplotype_note": note}


def filter_pairs(pairs: list[dict]) -> list[dict]:
    """D2: CPIC level A, A/B or B pairs of the v1 genes only."""
    return [p for p in pairs if p.get("genesymbol") in SUPPORTED_GENES
            and p.get("cpiclevel") in LEVELS]


def classification_for(gene: str, drug: str, lookup: str, recs: list[dict]):
    """-> (classification map or None, other_genes). Multi-gene recommendation rows
    omit the classification for the whole pair and name the other genes."""
    rows = [r for r in recs if r.get("drugname") == drug and gene in (r.get("lookupkey") or {})]
    others = sorted({g for r in rows for g in (r.get("lookupkey") or {}) if g != gene})
    if others:
        return None, others
    if not rows:
        return None, []
    cl: dict = {}
    for r in rows:
        k = str(r["lookupkey"][gene]).strip()
        if lookup == "activity_score" and is_numeric(k):
            k = canonical_score(k)
        pop = str(r.get("population") or "general").strip()
        val = r.get("classification")
        prev = cl.setdefault(k, {}).get(pop)
        if prev is not None and prev != val:
            raise BuildError(f"{gene} x {drug}: conflicting classification for {k}/{pop}")
        cl[k][pop] = val
    return cl, []


def recommendation_text_for(gene: str, drug: str, lookup: str, recs: list[dict]):
    """-> (recommendation map, implication map), keyed like the classification map
    (phenotype key -> population -> text): CPIC's own wording of what to do for that
    phenotype and of what the phenotype means for the drug. Empty where CPIC gives no
    text. Only single-gene rows, as `classification_for` (a multi-gene row's text is
    about a combination this tool does not call)."""
    rec: dict = {}
    imp: dict = {}
    for r in recs:
        key = r.get("lookupkey") or {}
        if r.get("drugname") != drug or set(key) != {gene}:
            continue
        k = str(key[gene]).strip()
        if lookup == "activity_score" and is_numeric(k):
            k = canonical_score(k)
        pop = str(r.get("population") or "general").strip()
        implication = r.get("implications")
        if isinstance(implication, dict):
            implication = implication.get(gene)
        for out, val, what in ((rec, r.get("drugrecommendation"), "recommendation"),
                               (imp, implication, "implication")):
            val = " ".join(str(val or "").split())
            if not val or val.lower() == "n/a":
                continue
            prev = out.setdefault(k, {}).get(pop)
            if prev is not None and prev != val:
                raise BuildError(f"{gene} x {drug}: conflicting {what} for {k}/{pop}")
            out[k][pop] = val
    return rec, imp


def build_drugs(gene: str, lookup: str, pairs: list[dict], recs: list[dict]) -> list[dict]:
    out = []
    for p in sorted(filter_pairs(pairs), key=lambda p: p["drugname"]):
        if p["genesymbol"] != gene:
            continue
        cl, others = classification_for(gene, p["drugname"], lookup, recs)
        d = {"drug": p["drugname"], "rxnorm": p.get("drugid"), "level": p["cpiclevel"],
             "guideline_name": p.get("guidelinename"), "guideline_url": p.get("guidelineurl"),
             "other_genes": others}
        if cl:
            d["classification"] = cl
            rec, imp = recommendation_text_for(gene, p["drugname"], lookup, recs)
            if rec:
                d["recommendation"] = rec
            if imp:
                d["implication"] = imp
        out.append(d)
    return out


def build_phenotypes(gene: str, lookup: str, results: list[dict], alleles: dict):
    """-> (phenotypes, phenotype_gaps). Keys: function pairs (`function_key`) or canonical
    activity scores (plus CPIC's `n/a`). Every key the gene's alleles can produce is
    present; one CPIC's lookup lacks is an explicit null with a reason, never invented."""
    phen: dict = {}
    for r in results:
        if r.get("genesymbol") != gene:
            continue
        if lookup == "activity_score":
            keys = [canonical_score(r.get("activityscore"))]
        else:
            keys = [function_key(l["function1"], l["function2"])
                    for l in r.get("gene_result_lookup") or []]
        for k in keys:
            if k in phen and phen[k] != r["result"]:
                raise BuildError(f"{gene}: CPIC lookup gives two phenotypes for {k}")
            phen[k] = r["result"]
    need = required_phenotype_keys(lookup, alleles)
    gaps = {}
    for k in sorted(need - set(phen)):
        phen[k] = None
        gaps[k] = ("CPIC's gene_result_lookup has no entry for this "
                   + ("activity score" if lookup == "activity_score" else "function pair"))
    return phen, gaps


def required_phenotype_keys(lookup: str, alleles: dict) -> set:
    if lookup == "activity_score":
        nums = sorted({canonical_score(a["activity"]) for a in alleles.values()
                       if is_numeric(a.get("activity"))})
        need = {canonical_score(Decimal(a) + Decimal(b))
                for i, a in enumerate(nums) for b in nums[i:]}
        if any(a.get("function") is not None and not is_numeric(a.get("activity"))
               for a in alleles.values()):
            need.add("n/a")
        return need
    funcs = sorted({a["function"] for a in alleles.values() if a.get("function") is not None})
    return {function_key(a, b) for i, a in enumerate(funcs) for b in funcs[i:]}


def min_forms(ref37: str, alts37: list[str], where: str) -> dict:
    out = {}
    for alt in alts37:
        r, a = trim_min(ref37, alt)
        if len(r) >= 2 and len(a) >= 2 and r[1] == a[1]:
            raise BuildError(f"{where}: {ref37}>{alt} is not left-aligned")
        out[alt] = [r, a]
    if len({tuple(v) for v in out.values()}) != len(out):
        raise BuildError(f"{where}: two alts share a minimal form")
    return out


def reduce_single_variant(gene: str, sites: list[dict], alleles: dict, ref_name: str):
    """Keep only the SINGLE_VARIANT_SITES site, the reference allele and the one allele
    defined by that site alone. -> (sites, alleles, dropped_site_ids, dropped_allele_names)."""
    rsid = SINGLE_VARIANT_SITES[gene]
    keep = [s for s in sites if s.get("rsid") == rsid]
    if len(keep) != 1:
        raise BuildError(f"{gene}: expected exactly one site {rsid}, found {len(keep)}")
    sid = keep[0]["id"]
    var = [n for n, a in alleles.items() if n != ref_name and set(a["defs"]) == {sid}]
    if len(var) != 1:
        raise BuildError(f"{gene}: expected one allele defined by {rsid} alone, found {var}")
    kept = {}
    for n in (ref_name, var[0]):
        a = dict(alleles[n])
        a["defs"] = {sid: a["defs"][sid]}
        kind = "reference" if n == ref_name else "variant"
        a["label"] = f"{rsid} {kind} ({a['defs'][sid]})"
        a["cpic_allele"] = n
        kept[n] = a
    dropped_sites = [s["id"] for s in sites if s["id"] != sid]
    dropped_alleles = sorted(n for n in alleles if n not in kept)
    return keep, kept, dropped_sites, dropped_alleles


def allele_frequency(freq, where: str) -> dict:
    """CPIC's `allele.frequency` map (population group -> fraction) with the nulls dropped
    and the values rounded, for display only (D19: frequencies never change a call)."""
    if freq is None:
        return {}
    if not isinstance(freq, dict):
        raise BuildError(f"{where}: CPIC frequency is not an object: {str(freq)[:80]}")
    out = {}
    for pop, v in freq.items():
        if v is None:
            continue
        if not isinstance(v, (int, float)) or isinstance(v, bool) or not 0 <= v <= 1:
            raise BuildError(f"{where}: CPIC frequency for {pop} is not a fraction: {v!r}")
        out[str(pop).strip()] = round(float(v), 5)
    return dict(sorted(out.items()))


def display_notes(gene: str, ref_name: str, alleles: dict, sites: list[dict]) -> list[str]:
    if ref_name == "*1" or "*1" not in alleles:
        return []
    by_id = {s["id"]: s for s in sites}
    where = ", ".join((by_id[i].get("rsid") or i) for i in sorted(alleles["*1"]["defs"]))
    return [f"CPIC's reference allele for {gene} is {ref_name} (it matches the reference "
            f"sequence); the familiar *1 is itself defined at {where}, so an ordinary genome "
            f"is usually reported as *1, and {ref_name} appears only when the genome carries "
            "the reference-sequence base there"]


def assemble_gene(gene, cpic, positions_by_gene, lift, seq_lookup, pharmcat_version, log):
    """Build one gene entry from the CPIC responses. `lift(chrom38, pos38, length)` and
    `seq_lookup(chrom37, pos37, length)` are injected so this stays testable.
    -> (entry, stats)."""
    defs = [d for d in cpic["definitions"] if d.get("genesymbol") == gene]
    if not defs:
        raise BuildError(f"{gene}: CPIC returned no allele definitions")
    refs = [d for d in defs if d.get("matchesreferencesequence")]
    if len(refs) != 1:
        raise BuildError(f"{gene}: expected one reference allele, found {len(refs)}")
    ref_name = refs[0]["name"]
    info = {a["name"]: a for a in cpic["alleles"] if a.get("genesymbol") == gene}
    cg = next((g for g in cpic["gene"] if g.get("symbol") == gene), None)
    if cg is None:
        raise BuildError(f"{gene}: CPIC gene record missing")
    lookup = "activity_score" if cg.get("lookupmethod") == "ACTIVITY_SCORE" else "function_pair"
    rows = positions_by_gene.get(gene, [])
    skipped, stats = [], {"structural": 0, "definitionless": 0, "skew": 0}
    # 1. CPIC sites and their join to the positions VCF
    cpic_sites = {}
    for d in defs:
        for v in d.get("allele_location_value") or []:
            sl = v["sequence_location"]
            cpic_sites.setdefault(sl["position"], sl)
    joined, missing = {}, set()
    for pos, sl in cpic_sites.items():
        r = join_site(pos, sl.get("chromosomelocation"), rows)
        if r is None:
            missing.add(pos)
            log(f"  {gene}: CPIC site {sl.get('dbsnpid') or '-'} GRCh38 {pos} "
                f"({sl.get('chromosomelocation')}) has no row in PharmCAT positions "
                f"{pharmcat_version}")
        else:
            if sl.get("dbsnpid") and r["id"] and sl["dbsnpid"] != r["id"]:
                log(f"  {gene}: note rsID differs at GRCh38 {pos}: CPIC {sl['dbsnpid']}, "
                    f"PharmCAT {r['id']}")
            joined[pos] = r
    # 2. allele selection: skip structural, definition-less and skew-affected alleles
    kept_defs = {}
    for d in sorted(defs, key=lambda d: d["name"]):
        n = d["name"]
        locs = d.get("allele_location_value") or []
        if d.get("structuralvariation"):
            skipped.append({"allele": n, "reason": "structural"})
            stats["structural"] += 1
        elif not locs:
            skipped.append({"allele": n, "reason": "no defining variants"})
            stats["definitionless"] += 1
        elif n != ref_name and any(v["sequence_location"]["position"] in missing
                                   for v in locs):
            skipped.append({"allele": n, "reason": _SKEW_REASON.format(v=pharmcat_version)})
            stats["skew"] += 1
        else:
            kept_defs[n] = d
    used_pos = {v["sequence_location"]["position"] for n, d in kept_defs.items()
                if n != ref_name for v in d["allele_location_value"]}
    ref_vals = {v["sequence_location"]["position"]: v["variantallele"]
                for v in refs[0]["allele_location_value"]}
    # 3. map strings, lift, verify
    sites, by_pos = [], {}
    for pos in sorted(used_pos):
        r = joined[pos]
        sl = cpic_sites[pos]
        where = f"{gene} {sl.get('dbsnpid') or '-'} GRCh38 {r['chrom']}:{r['pos']}"
        if pos not in ref_vals:
            raise BuildError(f"{where}: reference allele {ref_name} has no value here")
        # SNVs use literal GRCh38 bases. Check before mapping, since indel
        # shorthand in map_allele_string maps any reference value to the VCF REF.
        if not _is_indel_row(r) and ref_vals[pos] != r["ref"]:
            raise BuildError(f"{where}: CPIC reference value {ref_vals[pos]!r} is not the "
                             f"GRCh38 REF {r['ref']}")
        mapped = {}
        for n, d in kept_defs.items():
            for v in d["allele_location_value"]:
                if v["sequence_location"]["position"] == pos:
                    mapped[n] = map_allele_string(v["variantallele"], ref_vals[pos],
                                                  r["ref"], r["alts"], where)
        if mapped.get(ref_name) != r["ref"]:
            raise BuildError(f"{where}: CPIC reference value {ref_vals[pos]!r} is not the "
                             f"GRCh38 REF {r['ref']}")
        used = {x for s in mapped.values() for x in s.split("|")}
        chrom37, pos37 = lift(r["chrom"], r["pos"], len(r["ref"]))
        seq = seq_lookup(chrom37, pos37, len(r["ref"]))
        if seq is None:                      # collection pass: sequence not fetched yet
            ref37, inverted = r["ref"], False
        else:
            rsid = sl.get("dbsnpid") or r["id"]
            try:
                ref37, inverted = verify_site(r["ref"], seq, used,
                                              (gene, rsid) in INVERTED_ALLOWED)
            except BuildError as e:
                raise BuildError(f"{where} -> GRCh37 {chrom37}:{pos37}: {e}")
        pool = [r["ref"]] + r["alts"]
        if ref37 not in pool:
            raise BuildError(f"{where}: GRCh37 base {ref37} is not a VCF allele")
        alts37 = [a for a in pool if a != ref37]
        sid = f"{chrom37}:{pos37}:{ref37}"
        typ = "snv" if len(ref37) == 1 and all(len(a) == 1 for a in alts37) else "indel"
        site = {"id": sid, "chrom": chrom37, "pos37": pos37, "ref37": ref37,
                "alts37": alts37, "min": min_forms(ref37, alts37, where),
                "rsid": sl.get("dbsnpid") or r["id"],
                "grch38": {"chrom": r["chrom"], "pos": r["pos"], "ref": r["ref"],
                           "alt": ",".join(r["alts"])},
                "type": typ, "repeat": (sl.get("dbsnpid") or r["id"]) in REPEAT_RSIDS,
                "inverted": inverted, "verified": True}
        if typ != "snv":
            strings = {v["variantallele"]: mapped[n] for n, d in sorted(kept_defs.items())
                       for v in d["allele_location_value"]
                       if v["sequence_location"]["position"] == pos}
            log(f"  {gene} {site['rsid'] or sid}: CPIC strings -> VCF alleles: "
                + "; ".join(f"{k!r}->{v}" for k, v in sorted(strings.items()))
                + f"; min {site['min']}")
        sites.append(site)
        by_pos[pos] = (sid, mapped)
    # 4. alleles
    alleles = {}
    for n, d in kept_defs.items():
        a = info.get(n, {})
        entry = {"function": a.get("clinicalfunctionalstatus"), "defs": {}}
        if lookup == "activity_score":
            v = a.get("activityvalue")
            entry["activity"] = None if v is None else str(v)
        freq = allele_frequency(a.get("frequency"), f"{gene} {n}")
        if freq:
            entry["frequency"] = freq
        if (gene, n) in PHARMCAT_DENSE_SCORE:
            entry["score_dense"] = True
        for pos, (sid, mapped) in by_pos.items():
            if n in mapped:
                entry["defs"][sid] = mapped[n]
        alleles[n] = entry
    for g, n in PHARMCAT_DENSE_SCORE:
        if g == gene and n not in alleles:
            raise BuildError(f"{gene}: {n} is not in the bundle, so PharmCAT's dense-score "
                             "fix cannot be applied")
    entry = {"kind": "single_variant" if gene in SINGLE_VARIANT_GENES else "diplotype",
             "lookup": lookup, "reference_allele": ref_name}
    if gene in SINGLE_VARIANT_GENES:
        sites, alleles, d_sites, d_alleles = reduce_single_variant(gene, sites, alleles,
                                                                   ref_name)
        entry["site_rsid"] = SINGLE_VARIANT_SITES[gene]
        for n in d_alleles:
            skipped.append({"allele": n, "reason": "single-variant reduction"})
        stats["sv_dropped_sites"], stats["sv_dropped_alleles"] = len(d_sites), len(d_alleles)
    phen, gaps = build_phenotypes(gene, lookup, cpic["gene_results"], alleles)
    entry.update({"sites": sites, "alleles": alleles, "phenotypes": phen,
                  "phenotype_gaps": gaps,
                  "drugs": build_drugs(gene, lookup, cpic["pairs"], cpic["recommendations"]),
                  "skipped_alleles": sorted(skipped, key=lambda s: s["allele"]),
                  "display_notes": display_notes(gene, ref_name, alleles, sites)})
    entry.update(gene_notes(cg))
    return entry, stats


def count_body(genes: dict, provenance: dict) -> dict:
    """Header counts recomputed from the gene bodies (the integrity check compares)."""
    sites = [s for g in genes.values() for s in g["sites"]]
    skipped = [s for g in genes.values() for s in g["skipped_alleles"]]
    pairs = [d for g in genes.values() for d in g["drugs"]]
    return {
        "genes": len(genes), "sites": len(sites),
        "snv_sites": sum(1 for s in sites if s["type"] == "snv"),
        "non_snv_sites": sum(1 for s in sites if s["type"] != "snv"),
        "lifted": len(sites), "ref_verified": sum(1 for s in sites if s.get("verified")),
        "inverted_sites": sum(1 for s in sites if s.get("inverted")),
        "skipped_alleles": sum(1 for s in skipped
                               if s["reason"] not in ("structural", "single-variant reduction")),
        "skipped_structural": sum(1 for s in skipped if s["reason"] == "structural"),
        "single_variant_dropped_sites": {g: provenance["single_variant_dropped_sites"][g]
                                         for g in sorted(provenance["single_variant_dropped_sites"])},
        "single_variant_dropped_alleles": {
            g: sum(1 for s in genes[g]["skipped_alleles"]
                   if s["reason"] == "single-variant reduction")
            for g in genes if genes[g]["kind"] == "single_variant"},
        "drug_pairs": len(pairs),
        "pairs_without_guideline_url": sum(1 for d in pairs if not d.get("guideline_url")),
        "non_numeric_activity_alleles": {
            g: sum(1 for a in genes[g]["alleles"].values() if not is_numeric(a.get("activity")))
            for g in genes if genes[g]["lookup"] == "activity_score"},
        "alleles_without_function": {
            g: n for g in genes
            for n in [sum(1 for a in genes[g]["alleles"].values() if a.get("function") is None)]
            if n},
        "alleles_with_frequency": sum(1 for g in genes.values()
                                      for a in g["alleles"].values() if a.get("frequency")),
    }


# ─── integrity checks (each returns a list of failures) ──────────────────────
def check_sites(genes: dict) -> list[str]:
    bad = []
    for g, e in genes.items():
        for s in e["sites"]:
            for k in ("chrom", "pos37", "ref37", "alts37"):
                if not s.get(k):
                    bad.append(f"{g} site {s.get('id')} lacks {k}")
            if not s.get("verified"):
                bad.append(f"{g} site {s.get('id')} not verified")
    return bad


def check_alleles(genes: dict) -> list[str]:
    bad = []
    for g, e in genes.items():
        ids = {s["id"] for s in e["sites"]}
        for n, a in e["alleles"].items():
            if "function" not in a:
                bad.append(f"{g} {n} has no function key")
            if e["lookup"] == "activity_score" and "activity" not in a:
                bad.append(f"{g} {n} has no activity key")
            if not set(a["defs"]) <= ids:
                bad.append(f"{g} {n} names an unknown site")
        if set(e["alleles"][e["reference_allele"]]["defs"]) != ids:
            bad.append(f"{g} reference allele is not dense")
    return bad


def check_single_variant(genes: dict, counts: dict) -> list[str]:
    bad = []
    for g in SINGLE_VARIANT_GENES:
        e = genes.get(g)
        if e is None:
            bad.append(f"{g} missing")
            continue
        if len(e["sites"]) != 1 or e["sites"][0].get("rsid") != SINGLE_VARIANT_SITES[g]:
            bad.append(f"{g} is not reduced to {SINGLE_VARIANT_SITES[g]}")
        if len(e["alleles"]) != 2:
            bad.append(f"{g} has {len(e['alleles'])} alleles, expected 2")
        n = sum(1 for s in e["skipped_alleles"] if s["reason"] == "single-variant reduction")
        if counts["single_variant_dropped_alleles"].get(g) != n:
            bad.append(f"{g} dropped-allele count mismatch")
    return bad


def check_min_forms(genes: dict) -> list[str]:
    bad = []
    for g, e in genes.items():
        for s in e["sites"]:
            pairs = []
            for alt in s["alts37"]:
                r, a = trim_min(s["ref37"], alt)
                if s["min"].get(alt) != [r, a]:
                    bad.append(f"{g} {s['id']} min form for {alt} is wrong")
                if len(r) >= 2 and len(a) >= 2 and r[1] == a[1]:
                    bad.append(f"{g} {s['id']} {s['ref37']}>{alt} not left-aligned")
                pairs.append((r, a))
            if len(set(pairs)) != len(pairs):
                bad.append(f"{g} {s['id']} min forms not distinct")
    return bad


def check_core_alleles(genes: dict) -> list[str]:
    return [f"core allele {g} {n} is not a matchable allele in the bundle"
            for g, n in CORE_ALLELES if n not in (genes.get(g) or {}).get("alleles", {})]


def check_dpyd(genes: dict) -> list[str]:
    e = genes.get("DPYD")
    if e is None:
        return ["DPYD missing"]
    bad = []
    if not e.get("phase_note"):
        bad.append("DPYD has no phase_note (CPIC notesondiplotype)")
    multi = [n for n, a in e["alleles"].items()
             if n != e["reference_allele"] and len(a["defs"]) > 1]
    if any("HapB3" not in n for n in multi) or len(multi) > 1:
        bad.append(f"DPYD multi-site alleles other than HapB3: {multi}")
    return bad


def check_counts(bundle: dict) -> list[str]:
    want = count_body(bundle["genes"], bundle["provenance"])
    return [f"counts.{k} is {bundle['counts'].get(k)!r}, body gives {v!r}"
            for k, v in want.items() if bundle["counts"].get(k) != v]


def integrity_failures(bundle: dict) -> list[str]:
    g = bundle["genes"]
    return (check_sites(g) + check_alleles(g) + check_single_variant(g, bundle["counts"])
            + check_min_forms(g) + check_core_alleles(g) + check_dpyd(g) + check_counts(bundle)
            + ([] if set(g) == set(SUPPORTED_GENES) else ["gene set differs from D9"]))


def assemble_header(genes: dict, cpic_release: dict, date_accessed: str,
                    pharmcat_version: str, positions_file: str, sv_sites: dict) -> dict:
    cpic_ver = str(cpic_release.get("tag_name", "")).lstrip("v")
    skipped = [{"gene": g, **s} for g in sorted(genes) for s in genes[g]["skipped_alleles"]
               if s["reason"] != "single-variant reduction"]
    prov = {"cpic_version": cpic_ver,
            "cpic_data_release_date": str(cpic_release.get("published_at", ""))[:10],
            "date_accessed": date_accessed, "pharmcat_version": pharmcat_version,
            "pharmcat_positions_file": positions_file,
            "source_urls": {"cpic_api": CPIC_API, "cpic_data": "https://github.com/cpicpgx/cpic-data",
                            "pharmcat_positions": PHARMCAT_URL.format(v=pharmcat_version),
                            "liftover_chain": CHAIN_URL, "grch37_sequence": ENSEMBL_URL},
            "genome_build": "GRCh37", "licence_note": LICENCE_NOTE,
            "source_note": ("allele definitions, functions, activity values, frequencies, "
                            "phenotypes and drug pairs were read from the live CPIC API on "
                            f"{date_accessed}; the API can be ahead of the cpic-data release "
                            f"tag recorded here ({cpic_ver or 'unknown'})"),
            "skipped_alleles": skipped,
            "inverted_sites": [f"{g} {s.get('rsid') or s['id']}" for g in sorted(genes)
                               for s in genes[g]["sites"] if s.get("inverted")],
            "single_variant_dropped_sites": dict(sorted(sv_sites.items()))}
    b = {"schema_version": SCHEMA_VERSION,
         "panel_version": f"cpic-{cpic_ver}+pharmcat-{pharmcat_version}",
         "provenance": prov, "genes": genes}
    b["counts"] = count_body(genes, prov)
    return b


def write_bundle(bundle: dict, path: str) -> int:
    text = json.dumps(bundle, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n"
    d = os.path.dirname(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(prefix=".pgx_panel.", dir=d)
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(text)
    os.replace(tmp, path)
    return len(text.encode("utf-8"))


# ─── CLI ─────────────────────────────────────────────────────────────────────
def _inside_repo(path: str) -> bool:
    p, r = os.path.realpath(path), os.path.realpath(REPO)
    return p == r or p.startswith(r + os.sep)


def parse_args(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta")
    ap.add_argument("--pharmcat-positions")
    ap.add_argument("--chain")
    ap.add_argument("--download-dir")
    ap.add_argument("--date-accessed")
    ap.add_argument("--output", default=DEFAULT_OUTPUT)
    return ap.parse_args(argv)


def main(argv=None) -> int:
    try:
        args = parse_args(argv)
    except SystemExit as e:
        return 2 if e.code else 0
    date = args.date_accessed or datetime.date.today().isoformat()
    try:
        if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", date):
            raise ValueError
        datetime.date.fromisoformat(date)
    except ValueError:
        print(f"error: --date-accessed must be YYYY-MM-DD, got {date!r}", file=sys.stderr)
        return 2
    if args.download_dir and _inside_repo(args.download_dir):
        print("error: --download-dir must be outside the repository", file=sys.stderr)
        return 2
    ddir = args.download_dir or tempfile.mkdtemp(prefix="pgx-build-")
    os.makedirs(ddir, exist_ok=True)
    print(f"download dir: {ddir}")
    try:
        return _run(args, ddir, date)
    except BuildError as e:
        print(f"build failed: {e}", file=sys.stderr)
        return 1


def _run(args, ddir: str, date: str) -> int:
    f = Fetcher(ddir)
    # positions
    if args.pharmcat_positions:
        ppath = args.pharmcat_positions
        header, rows = read_positions(ppath)
        pver = pharmcat_version_of(ppath, header)
        if not pver:
            raise BuildError(f"cannot tell the PharmCAT version of {ppath}")
    else:
        pver = PHARMCAT_VERSION
        ppath = os.path.join(f.cache, f"pharmcat_positions_{pver}.vcf")
        body = f.get(PHARMCAT_URL.format(v=pver), os.path.basename(ppath))
        print(f"PharmCAT positions {pver}: {len(body)} bytes"
              + ("" if len(body) == PHARMCAT_POSITIONS_SIZE
                 else f" (expected {PHARMCAT_POSITIONS_SIZE})"))
        header, rows = read_positions(ppath)
    by_gene: dict = {}
    for r in rows:
        by_gene.setdefault(r["gene"], []).append(r)
    # chain
    chain = args.chain or config.liftover_chain_path()
    if not os.path.exists(chain):
        chain = os.path.join(f.cache, "hg38ToHg19.over.chain.gz")
        f.get(CHAIN_URL, os.path.basename(chain))
        print(f"chain: downloaded {CHAIN_URL}")
    print(f"chain: {chain}")
    from pyliftover import LiftOver
    lo = LiftOver(chain)
    cpic = fetch_cpic(f)
    print(f"CPIC {cpic['release']['tag_name']} ({cpic['release'].get('published_at', '')[:10]}): "
          f"{len(cpic['definitions'])} allele definitions, {len(cpic['alleles'])} alleles, "
          f"{len(cpic['pairs'])} pairs, {len(cpic['recommendations'])} recommendation rows")
    # pass 1: gather every GRCh37 region to verify, so Ensembl is asked in batches
    regions: dict = {}

    def lift(c, p, n):
        return lift_record(lo.convert_coordinate, c, p, n)

    def collect(c, p, n):
        regions[(c, p, p + n - 1)] = None
        return None

    if not args.fasta:
        for g in SUPPORTED_GENES:
            assemble_gene(g, cpic, by_gene, lift, collect, pver, lambda *_: None)
        seqs = ensembl_sequences(f, list(regions))
        print(f"GRCh37 sequence: Ensembl endpoint, {len(seqs)} regions")

        def seq_lookup(c, p, n):
            return seqs[(c, p, p + n - 1)]
    else:
        print(f"GRCh37 sequence: local FASTA {args.fasta}")

        def seq_lookup(c, p, n):
            return read_fasta_ref(args.fasta, f"chr{c}", p, n)
    genes, sv_sites, stats = {}, {}, {}
    for g in SUPPORTED_GENES:
        genes[g], stats[g] = assemble_gene(g, cpic, by_gene, lift, seq_lookup, pver, print)
        if g in SINGLE_VARIANT_GENES:
            sv_sites[g] = stats[g]["sv_dropped_sites"]
    bundle = assemble_header(genes, cpic["release"], date, pver,
                             os.path.basename(ppath), sv_sites)
    bad = integrity_failures(bundle)
    if bad:
        raise BuildError("integrity checks failed:\n  " + "\n  ".join(bad))
    size = write_bundle(bundle, args.output)
    c = bundle["counts"]
    print(f"genes {c['genes']}; sites {c['sites']} ({c['snv_sites']} SNV, {c['non_snv_sites']} "
          f"indel/repeat); lifted {c['lifted']}; REF-verified {c['ref_verified']}; inverted "
          f"{c['inverted_sites']}: {', '.join(bundle['provenance']['inverted_sites'])}")
    print(f"skipped alleles {c['skipped_alleles']} (+{c['skipped_structural']} structural): "
          + "; ".join(f"{s['gene']} {s['allele']} ({s['reason']})"
                      for s in bundle["provenance"]["skipped_alleles"]))
    print(f"single-variant dropped sites {c['single_variant_dropped_sites']}, alleles "
          f"{c['single_variant_dropped_alleles']}")
    print(f"non-numeric activity alleles {c['non_numeric_activity_alleles']}; alleles without "
          f"a CPIC function {c['alleles_without_function']}")
    for g in SUPPORTED_GENES:
        gaps = genes[g]["phenotype_gaps"]
        print(f"  {g}: {len(genes[g]['sites'])} sites, {len(genes[g]['alleles'])} alleles, "
              f"{len(genes[g]['drugs'])} drug pairs"
              + (f", phenotype gaps {sorted(gaps)}" if gaps else ""))
    print(f"alleles with CPIC frequency data {c['alleles_with_frequency']}")
    print(f"drug pairs {c['drug_pairs']} ({c['pairs_without_guideline_url']} without guideline "
          f"URL); network requests {f.network_calls}")
    print(f"wrote {args.output}: {size} bytes")
    return 0


if __name__ == "__main__":
    sys.exit(main())
