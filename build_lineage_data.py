#!/usr/bin/env python3
"""Build the bundled lineage data files for the `lineage()` tool (specs/lineage/spec.md).

    build_lineage_data.py --download-dir DIR [--download] [--only mt|y|both]
                          [--out-dir mcp_server] [--record-hashes]

Outputs (checked in; the tool never downloads anything at run time):
  - mcp_server/lineage_mt.json  PhyloTree Build 17 (HaploGrep's phylotree-rcrs 17.3):
    tree, weights, alignment rules, ignored hotspot tokens, rCRS.
  - mcp_server/lineage_y.json   YFull YTree structure joined with YBrowse GRCh37
    positions, kept only where 1000 Genomes (Poznik et al. 2016) or the GRCh37 reference
    plus Poznik's ancestral-allele list confirms them (decision D3), inside the Poznik
    callable mask, pruned to nodes with at least three markers (D4).

Every source is pinned in SOURCES (URL, version, sha256, licence) so the owner can swap a
source in one place. A missing, unverified or mismatching source exits 1 and writes nothing.
`--record-hashes` prints the sha256 of every source of the selected part and exits 0
without writing any output. `--download-dir` must be outside the repository.

Exit codes: 0 success, 1 source/filter/validation failure, 2 usage error. Same inputs give
byte-identical outputs (sorted keys, fixed separators, no timestamps). Stdlib only, apart
from importing the runtime's pure `place_y` (so build and runtime walk the tree alike).
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
import tarfile
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import Literal, NamedTuple, NotRequired, TypedDict

ROOT = os.path.dirname(os.path.abspath(__file__))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
from mcp_server.lineage_placement import (  # noqa: E402
    MarkerState, YNode, YWalk, in_mask, max_emitted_steps, place_y,
)

SCRIPT_VERSION = "build_lineage_data.py 1"
NOTICE_PATH = os.path.join(ROOT, "mcp_server", "LINEAGE_DATA.md")
RETRIEVED = "2026-12-10"

# ── every source choice lives here (D3: the owner can swap a source in one place) ──────
SOURCES = {
    "phylotree_rcrs": {
        "part": "mt", "file": "phylotree-rcrs-17.3.zip",
        "name": "HaploGrep phylotree-rcrs-17 (PhyloTree Build 17)",
        "url": "https://github.com/genepi/phylotree-rcrs-17/releases/download/17.3/"
               "phylotree-rcrs-17.3.zip",
        "version": "17.3",
        "sha256": "5278133257f519fb94572eb9e6266ea24b34546cab32f26587700291e0103736",
        "licence": "MIT",
        "licence_note": "Copyright (c) 2022 Institute of Genetic Epidemiology (HaploGrep "
                        "package); tree content is PhyloTree Build 17 (van Oven 2015), "
                        "which publishes no licence statement",
    },
    "yfull_tree": {
        "part": "y", "file": "yfull_current_tree_14.06.0.json",
        "name": "YFull YTree",
        "url": "https://raw.githubusercontent.com/YFullTeam/YTree/"
               "bdc9bb4d8db72abc7658362f258dbc2a63e34789/current_tree.json",
        "version": "14.06.0", "commit": "bdc9bb4d8db72abc7658362f258dbc2a63e34789",
        "sha256": "98c6d8e0642533c01070142edad2a693c30ed86f972b1deb519218209a91df6d",
        "licence": "CC BY 4.0",
        "licence_note": "YFull YTree, https://github.com/YFullTeam/YTree (LICENSE.md: "
                        "Creative Commons Attribution 4.0 International)",
    },
    "yfull_version": {
        "part": "y", "file": "yfull_current_version_14.06.0.txt",
        "name": "YFull YTree version file",
        "url": "https://raw.githubusercontent.com/YFullTeam/YTree/"
               "bdc9bb4d8db72abc7658362f258dbc2a63e34789/current_version.txt",
        "version": "14.06.0", "commit": "bdc9bb4d8db72abc7658362f258dbc2a63e34789",
        "sha256": "0273ae4d6ed7798218c1f765048626684d200febdce157643920c1700123dc84",
        "licence": "CC BY 4.0",
        "licence_note": "same repository and commit as the YFull tree",
    },
    "ybrowse_snps": {
        "part": "y", "file": "snps_hg19.csv",
        "name": "YBrowse snps_hg19.csv",
        "url": "https://ybrowse.org/gbrowse2/gff/snps_hg19.csv",
        "version": "2017-12-17 snapshot (hg19, frozen)",
        "sha256": "9ebc0b217d906f39a0aa6c0df572e44daed17d415993896dff7dd4274ff111fa",
        "licence": "CC BY-SA (as stated in the YBrowse hg19 VCF header; contested)",
        "licence_note": "YBrowse VCF header: \"CC-BY-SA Thomas Krahn (2016).\"; a third-party "
                        "site (ysnp.info) states YBrowse retains full rights; see "
                        "LINEAGE_DATA.md",
    },
    "poznik_mask": {
        "part": "y", "file": "chrY_callable_regions.20130802.bed",
        "name": "1000 Genomes chrY callable regions (Poznik et al. 2013)",
        "url": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/"
               "chrY/chrY_callable_regions.20130802.bed",
        "version": "20130802",
        "sha256": "f065040f8f416e2a8980024a1cd7d028fa5a76915709d5205bb2c0eafe7f6bfd",
        "licence": "IGSR open data (cite)",
        "licence_note": "IGSR: data available without embargo; use should be cited "
                        "(Poznik et al. 2013, PMID 23908239)",
    },
    "poznik_1000y": {
        "part": "y", "file": "1000Y.Supplementary.Data.File.20160224.tar.gz",
        "name": "1000 Genomes Y supplementary data (Poznik et al. 2016)",
        "url": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/"
               "chrY/1000Y.Supplementary.Data.File.20160224.tar.gz",
        "version": "20160224",
        "sha256": "55cb15ffb62dbd193932d750fc5c615f7820c6d361a5b78aa607432edeb35307",
        "licence": "IGSR open data (cite)",
        "licence_note": "IGSR: data available without embargo; use should be cited "
                        "(Poznik et al. 2016, PMID 27111036)",
    },
    "ensembl_chry": {
        "part": "y", "file": "Homo_sapiens.GRCh37.75.dna.chromosome.Y.fa.gz",
        "name": "Ensembl GRCh37 release 75 chromosome Y",
        "url": "https://ftp.ensembl.org/pub/release-75/fasta/homo_sapiens/dna/"
               "Homo_sapiens.GRCh37.75.dna.chromosome.Y.fa.gz",
        "version": "GRCh37 release 75",
        "sha256": "9bc3b9bd01f6473f85bf2230ea1345f583c769cbab8eb74f5158eedecbb06fc5",
        "licence": "Ensembl open data",
        "licence_note": "Ensembl data are available without restriction; GRCh37 reference "
                        "sequence from the Genome Reference Consortium",
    },
}

# Digests of the two inner files of the phylotree zip, as recorded by the research
# (prefix...suffix form; a full hex digest is accepted too).
MT_INNER_SHA256 = {"tree.xml": "5490d375...d85b1", "weights.txt": "d0962699...ab92a"}

# Measured counts of the pinned mtDNA inputs (exit 1 on any difference). Research recorded
# 112 rules; the pinned rules.csv has 121 data rows (see plan.md Deviations).
MT_EXPECTED = {"nodes": 5435, "polys": 13384, "rules_rows": 121, "hotspots": 13}
MT_ROOT = "H2a2a1"
MT_COMMON_H = ("263G", "750G", "1438G", "4769G", "8860G", "15326G")
MT_IGNORED_POSITIONS = [3107]
MT_RCRS_LEN = 16569
MT_MAX_PATH = 80

Y_ROOT_NAME = "Y-Adam"
Y_MASK_INTERVALS = 42
Y_MIN_REPORTABLE_MARKERS = 3          # D4
Y_BUILD_MIN_REPORTABLE_NODES = 100    # unvalidated heuristics (spec "Build script")
Y_BUILD_MIN_MARKERS = 600
Y_BUNDLE_MAX_BYTES = 4_000_000   # D10: a guard; must not prune the pinned sources
Y_STEP_MAX_CHARS = 212          # D12, as mcp_server/lineage.py
Y_PATH_MAX_CHARS = 10_600
Y_MARKER_NAME_MAX = 30
Y_PROVENANCE_RESERVE = 20_000         # bytes kept free for the provenance block
Y_FILTERS = ("no_ybrowse_record", "ambiguous_alias_or_position", "not_snv", "outside_mask",
             "reference_base_matches_neither_allele", "poznik_disagrees",
             "poznik_polarity_unconfirmed", "not_confirmed",
             "reference_path_inconsistent", "node_too_thin")

_TOKEN = re.compile(r"^(\d+)(?:([ACGT])|(d)|\.(\d+)([ACGT]+)|\.(X)([ACGT]))(!{0,2})$")


class BuildError(Exception):
    """A source, filter or validation failure: exit 1, write nothing."""


def say(msg: str) -> None:
    print(msg, flush=True)


# ── tokens ─────────────────────────────────────────────────────────────────────
_Token = (tuple[int, Literal["snv", "insx"], str, str]
          | tuple[int, Literal["del"], None, str]
          | tuple[int, Literal["ins"], tuple[int, str], str])


def parse_token(tok: str) -> _Token | None:
    """-> (pos, kind, payload, suffix) or None. kind: snv | del | ins | insx."""
    m = _TOKEN.match(tok)
    if not m:
        return None
    pos = int(m.group(1))
    suffix = m.group(8)
    if m.group(2):
        return pos, "snv", m.group(2), suffix
    if m.group(3):
        return pos, "del", None, suffix
    if m.group(4):
        return pos, "ins", (int(m.group(4)), m.group(5)), suffix
    return pos, "insx", m.group(7), suffix


def expand_insertion(token: str) -> list[str]:
    """Compound insertion `p.nXY..` -> per-base [`p.nX`, `p.(n+1)Y`, ...], the `!`/`!!`
    suffix carried to each. Every other token is returned unchanged in a one-item list."""
    p = parse_token(token)
    if p is None or p[1] != "ins":
        return [token]
    pos, _, (n, bases), suffix = p
    return [f"{pos}.{n + i}{b}{suffix}" for i, b in enumerate(bases)]


def normalise_tokens(tokens: Iterable[str]) -> list[str]:
    """Expand every token to per-base form, keeping order and dropping duplicates."""
    out = []
    for t in tokens:
        for e in expand_insertion(t):
            if e not in out:
                out.append(e)
    return out


def strip_suffix(token: str) -> str:
    return token.rstrip("!")


def token_pos(token: str) -> int | None:
    p = parse_token(token)
    return p[0] if p else None


def measure_insertion_form(
    named_token_lists: Mapping[str, Iterable[str]],
) -> dict[str, dict[str, int]]:
    """Counts of single-base vs multi-base insertion tokens per input (and `.X` forms)."""
    out = {}
    for name, toks in named_token_lists.items():
        single = multi = insx = 0
        for t in toks:
            p = parse_token(t)
            if p and p[1] == "ins":
                if len(p[2][1]) == 1:
                    single += 1
                else:
                    multi += 1
            elif p and p[1] == "insx":
                insx += 1
        out[name] = {"single_base": single, "multi_base": multi, "variable_length_x": insx}
    return out


# ── mtDNA readers (pure, unit-tested on tiny inputs) ───────────────────────────────────
# The bundle and public readers use heterogeneous JSON arrays. Unpack those
# through a single checked adapter before consuming names, indices or polys.
_MtRows = list[list[object]]


class _MtNode(NamedTuple):
    name: str | None
    parent: int
    polys: list[str]


def _mt_nodes(rows: _MtRows) -> Iterator[_MtNode]:
    for name, parent, polys in rows:
        if not ((name is None or isinstance(name, str)) and isinstance(parent, int)
                and isinstance(polys, list) and all(isinstance(t, str) for t in polys)):
            raise BuildError("tree.xml: malformed haplogroup")
        yield _MtNode(name, parent, polys)


def parse_tree_xml(text: str) -> _MtRows:
    """HaploGrep tree.xml -> preorder [[name, parent_idx, polys]]."""
    return [list(node) for node in _parse_mt_nodes(text)]


def _parse_mt_nodes(text: str) -> list[_MtNode]:
    root = ET.fromstring(text)
    nodes: list[_MtNode] = []

    def walk(el: ET.Element, parent: int) -> None:
        idx = len(nodes)
        polys = [p.text.strip() for d in el.findall("details") for p in d.findall("poly")
                 if p.text and p.text.strip()]
        nodes.append(_MtNode(el.get("name"), parent, polys))
        for child in el.findall("haplogroup"):
            walk(child, idx)

    tops = root.findall("haplogroup")
    if len(tops) != 1:
        raise BuildError(f"tree.xml: expected one top-level haplogroup, found {len(tops)}")
    sys.setrecursionlimit(max(10000, sys.getrecursionlimit()))
    walk(tops[0], -1)
    return nodes


def parse_weights(text: str) -> tuple[dict[str, float], dict[str, int]]:
    """weights.txt -> (weights per-base token -> weight, stats). A multi-base insertion row
    expands to per-base tokens each inheriting the full weight; a collision keeps the
    larger weight. Rows for `X!` tokens are dropped (a profile never contains `!`)."""
    weights: dict[str, float] = {}
    stats = {"rows": 0, "backmutation_rows_dropped": 0, "rows_expanded": 0,
             "tokens_from_expansion": 0, "collisions": 0}
    for line in text.splitlines():
        if not line.strip():
            continue
        cols = line.split("\t")
        tok = cols[0].strip()
        stats["rows"] += 1
        p = parse_token(tok)
        if p is None:
            raise BuildError(f"weights.txt: malformed token {tok!r}")
        try:
            w = float(cols[1])
        except (IndexError, ValueError) as exc:
            raise BuildError(f"weights.txt: bad weight for {tok!r}") from exc
        if not 1.0 <= w <= 10.0:
            raise BuildError(f"weights.txt: weight {w} for {tok!r} outside [1, 10]")
        if p[3]:
            stats["backmutation_rows_dropped"] += 1
            continue
        toks = expand_insertion(tok)
        if len(toks) > 1:
            stats["rows_expanded"] += 1
            stats["tokens_from_expansion"] += len(toks)
        for t in toks:
            if t in weights:
                stats["collisions"] += 1
                weights[t] = max(weights[t], w)
            else:
                weights[t] = w
    return weights, stats


def _plain_token(token: str) -> bool:
    parsed = parse_token(token)
    return parsed is not None and not parsed[3]


def parse_rules(text: str) -> tuple[list[list[list[str]]], dict[str, int], list[str]]:
    """rules.csv (`error,expected`, tokens space-separated) -> (rules, stats, malformed).
    A row without exactly two fields, or with a token of undefined shape, is skipped and
    listed. Tokens are expanded to per-base form."""
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if not lines or lines[0].replace(" ", "").lower() != "error,expected":
        raise BuildError("rules.csv: missing 'error,expected' header")
    rules, malformed, raw_tokens = [], [], 0
    for ln in lines[1:]:
        fields = ln.split(",")
        if len(fields) != 2:
            malformed.append(ln)
            continue
        src, dst = fields[0].split(), fields[1].split()
        if not src or not dst or any(not _plain_token(t) for t in src + dst):
            malformed.append(ln)
            continue
        raw_tokens += len(src) + len(dst)
        rules.append([normalise_tokens(src), normalise_tokens(dst)])
    stats = {"rows": len(lines) - 1, "used": len(rules), "malformed_skipped": len(malformed),
             "tokens_added_by_expansion": sum(len(a) + len(b) for a, b in rules) - raw_tokens}
    return rules, stats, malformed


def parse_hotspots(yaml_text: str) -> list[str]:
    """The `hotspots:` list of tree.yaml (a flat list of quoted tokens)."""
    out, inside = [], False
    for ln in yaml_text.splitlines():
        if re.match(r"^hotspots\s*:", ln):
            inside = True
            continue
        if inside:
            m = re.match(r"^\s+-\s*\"?([^\"]+?)\"?\s*$", ln)
            if m:
                out.append(m.group(1))
            elif ln.strip() and not ln.startswith(" "):
                break
    for t in out:
        if not _plain_token(t):
            raise BuildError(f"tree.yaml: malformed hotspot token {t!r}")
    return out


def parse_fasta(text: str) -> str:
    lines = text.splitlines()
    if not lines or not lines[0].startswith(">"):
        raise BuildError("rcrs.fasta: no FASTA header")
    return "".join(ln.strip() for ln in lines[1:]).upper()


def expand_tree(nodes: _MtRows) -> tuple[_MtRows, int]:
    """Per-base form of every node's polys; -> (nodes, count of polys expanded)."""
    expanded, count = _expand_nodes(_mt_nodes(nodes))
    return [list(node) for node in expanded], count


def _expand_nodes(nodes: Iterable[_MtNode]) -> tuple[list[_MtNode], int]:
    expanded = 0
    out: list[_MtNode] = []
    for name, parent, polys in nodes:
        new = []
        for p in polys:
            e = expand_insertion(p)
            if len(e) > 1:
                expanded += 1
            new.extend(e)
        out.append(_MtNode(name, parent, new))
    return out, expanded


def check_back_mutations(nodes: _MtRows) -> dict[str, int]:
    """Walk root-to-node: plain X adds, X! removes (X must be present), X!! re-adds.
    -> counts; raises BuildError listing unmatched `X!` or undefined suffix forms."""
    return _back_mutations(_mt_nodes(nodes))


def _back_mutations(nodes: Iterable[_MtNode]) -> dict[str, int]:
    bang = bang2 = 0
    unmatched, bad = [], []
    state: list[set[str]] = []
    for name, parent, polys in nodes:
        cur = set(state[parent]) if parent >= 0 else set()
        for t in polys:
            p = parse_token(t)
            if p is None:
                bad.append(f"{name}:{t}")
                continue
            base = strip_suffix(t)
            if p[3] == "!":
                bang += 1
                if base not in cur:
                    unmatched.append(f"{name}:{t}")
                cur.discard(base)
            elif p[3] == "!!":
                bang2 += 1
                cur.add(base)
            else:
                cur.add(base)
        state.append(cur)
    if bad:
        raise BuildError(f"tree polys with an undefined form: {bad[:20]}")
    if unmatched:
        raise BuildError(f"{len(unmatched)} unmatched back-mutation tokens: {unmatched[:20]}")
    return {"bang": bang, "bang_bang": bang2, "unmatched": 0}


def strip_ignored(
    nodes: _MtRows, weights: dict[str, float], ignored: list[str], ignored_positions: list[int],
) -> tuple[_MtRows, dict[str, float], int, int]:
    """Remove tokens in `ignored` (suffix-stripped) or at `ignored_positions` from node
    polys and weights. -> (nodes, weights, polys_removed, weight_rows_removed)."""
    kept, weights, removed, wr = _strip_nodes(_mt_nodes(nodes), weights, ignored, ignored_positions)
    return [list(node) for node in kept], weights, removed, wr


def _strip_nodes(
    nodes: Iterable[_MtNode], weights: dict[str, float], ignored: list[str],
    ignored_positions: list[int],
) -> tuple[list[_MtNode], dict[str, float], int, int]:
    ig, igp = set(ignored), set(ignored_positions)

    def drop(t: str) -> bool:
        b = strip_suffix(t)
        return b in ig or token_pos(b) in igp

    removed = 0
    out: list[_MtNode] = []
    for name, parent, polys in nodes:
        keep = [t for t in polys if not drop(t)]
        removed += len(polys) - len(keep)
        out.append(_MtNode(name, parent, keep))
    w = {k: v for k, v in weights.items() if not drop(k)}
    wr = len(weights) - len(w)
    if any(drop(t) for _, _, polys in out for t in polys) or any(drop(k) for k in w):
        raise BuildError("ignored tokens remain after stripping")
    return out, w, removed, wr


def expected_sets(nodes: _MtRows) -> list[set[str]]:
    """Expected per-node sets (plain add, X! remove, X!! re-add), root to node."""
    return _expected_sets(_mt_nodes(nodes))


def _expected_sets(nodes: Iterable[_MtNode]) -> list[set[str]]:
    sets: list[set[str]] = []
    for _, parent, polys in nodes:
        cur = set(sets[parent]) if parent >= 0 else set()
        for t in polys:
            b = strip_suffix(t)
            if t.endswith("!!") or not t.endswith("!"):
                cur.add(b)
            else:
                cur.discard(b)
        sets.append(cur)
    return sets


def path_lengths(parents: list[int]) -> list[int]:
    depth = [0] * len(parents)
    for i, p in enumerate(parents):
        depth[i] = depth[p] + 1 if p >= 0 else 1
    return depth


# ── sources: download, hash, notice ────────────────────────────────────────────────────
def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def hash_matches(expected: str, actual: str) -> bool:
    """Full hex digest, or a `prefix...suffix` pin (both parts must match)."""
    if "..." in expected:
        pre, suf = expected.split("...", 1)
        return bool(pre) and bool(suf) and actual.startswith(pre) and actual.endswith(suf)
    return expected == actual


def check_source_hash(key: str, actual: str) -> None:
    expected = SOURCES[key].get("sha256") or ""
    if not expected:
        raise BuildError(f"{SOURCES[key]['file']}: no expected sha256 pinned in SOURCES; "
                         f"computed {actual} (paste it after reviewing the source)")
    if not hash_matches(expected, actual):
        raise BuildError(f"{SOURCES[key]['file']}: sha256 mismatch (expected {expected}, "
                         f"got {actual})")


def part_keys(only: str) -> list[str]:
    parts = {"mt": ("mt",), "y": ("y",), "both": ("mt", "y")}[only]
    return [k for k, s in SOURCES.items() if s["part"] in parts]


def fetch(keys: list[str], ddir: str) -> None:
    for k in keys:
        s = SOURCES[k]
        dest = os.path.join(ddir, s["file"])
        say(f"downloading {s['url']} -> {dest}")
        req = urllib.request.Request(s["url"], headers={"User-Agent": "lineage-data-build"})
        tmp = dest + ".part"
        with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as fh:
            while True:
                b = r.read(1 << 20)
                if not b:
                    break
                fh.write(b)
        os.replace(tmp, dest)


def source_paths(keys: list[str], ddir: str) -> dict[str, str]:
    paths = {}
    for k in keys:
        p = os.path.join(ddir, SOURCES[k]["file"])
        if not os.path.exists(p):
            raise BuildError(f"missing source file {p} (run with --download, or place "
                             f"{SOURCES[k]['file']} there)")
        paths[k] = p
    return paths


def check_notice(keys: list[str], notice_path: str | None = None) -> None:
    """Every source of the part being built must be named, with its sha256, in the
    checked-in notice file, so the notice and the provenance cannot drift."""
    path = notice_path or NOTICE_PATH
    try:
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
    except OSError as exc:
        raise BuildError(f"notice file {path} is missing") from exc
    missing = [SOURCES[k]["name"] for k in keys
               if SOURCES[k]["name"] not in text or SOURCES[k]["sha256"] not in text]
    if missing:
        raise BuildError(f"notice file {path} does not name these sources with their "
                         f"sha256: {missing}")


def provenance_entry(key: str, records_in: int, records_out: int) -> dict[str, str | int]:
    s = SOURCES[key]
    e: dict[str, str | int] = {
        "name": s["name"], "url": s["url"], "version": s["version"], "sha256": s["sha256"],
        "licence": s["licence"], "licence_note": s["licence_note"],
        "records_in": records_in, "records_out": records_out, "retrieved": RETRIEVED}
    if "commit" in s:
        e["commit"] = s["commit"]
    return e


def dumps(obj: object) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True) + "\n"


def write_json(path: str, obj: object) -> int:
    data = dumps(obj).encode("ascii")
    tmp = path + ".tmp"
    with open(tmp, "wb") as fh:
        fh.write(data)
    os.replace(tmp, path)
    return len(data)


# ── mtDNA build ────────────────────────────────────────────────────────────────────────
def read_mt_zip(path: str) -> dict[str, str]:
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())
        need = ("tree.xml", "weights.txt", "rules.csv", "tree.yaml", "rcrs.fasta")
        lack = [n for n in need if n not in names]
        if lack:
            raise BuildError(f"{path}: missing {lack}")
        raw = {n: z.read(n) for n in need}
    for n, pin in MT_INNER_SHA256.items():
        got = sha256_bytes(raw[n])
        if not hash_matches(pin, got):
            raise BuildError(f"{n} inside the phylotree zip: sha256 {got} does not match "
                             f"the pinned {pin}")
    return {n: b.decode("utf-8") for n, b in raw.items()}


class _MtBundle(TypedDict):
    schema_version: int
    kind: str
    tree_name: str
    rcrs: str
    insertion_form: str
    ignored: list[str]
    ignored_positions: list[int]
    rules: list[list[list[str]]]
    weights: dict[str, float]
    nodes: _MtRows
    provenance: NotRequired[dict[str, object]]


class _MtReport(TypedDict, total=False):
    nodes: int
    polys_before_expansion: int
    insertion_form: dict[str, dict[str, int]]
    ignored_tokens_from_expansion: int
    tree_polys_expanded: int
    polys_after_expansion: int
    back_mutations: dict[str, int]
    ignored_polys_removed: int
    ignored_weight_rows_removed: int
    weight_rows_not_in_tree_dropped: int
    weights: int
    weights_stats: dict[str, int]
    rules: dict[str, int]
    rules_malformed: list[str]
    common_h_polymorphisms: str
    max_path_names: int


def build_mt(
    files: Mapping[str, str], expected: Mapping[str, int | None] | None = None,
) -> tuple[_MtBundle, _MtReport]:
    """Pure conversion of the five phylotree inputs -> (bundle dict, report dict)."""
    exp = MT_EXPECTED if expected is None else expected
    rep: _MtReport = {}
    raw_nodes = _parse_mt_nodes(files["tree.xml"])
    n_polys = sum(len(p) for _, _, p in raw_nodes)
    rep["nodes"], rep["polys_before_expansion"] = len(raw_nodes), n_polys
    if exp.get("nodes") is not None and len(raw_nodes) != exp["nodes"]:
        raise BuildError(f"tree.xml: {len(raw_nodes)} nodes, expected {exp['nodes']}")
    if exp.get("polys") is not None and n_polys != exp["polys"]:
        raise BuildError(f"tree.xml: {n_polys} polys, expected {exp['polys']}")
    root_name, _, root_polys = raw_nodes[0]
    if root_name != MT_ROOT or root_polys:
        raise BuildError(f"tree.xml: root is {root_name!r} with {len(root_polys)} polys; "
                         f"expected {MT_ROOT} without polys")
    rcrs = parse_fasta(files["rcrs.fasta"])
    if len(rcrs) != MT_RCRS_LEN or set(rcrs) - set("ACGTN"):
        raise BuildError(f"rcrs.fasta: length {len(rcrs)} or alphabet is not rCRS")
    raw_weights_tokens = [ln.split("\t")[0].strip() for ln in files["weights.txt"].splitlines()
                          if ln.strip()]
    weights, wstats = parse_weights(files["weights.txt"])
    rules, rstats, malformed = parse_rules(files["rules.csv"])
    if exp.get("rules_rows") is not None and rstats["rows"] != exp["rules_rows"]:
        raise BuildError(f"rules.csv: {rstats['rows']} rows, expected {exp['rules_rows']}")
    hotspots = parse_hotspots(files["tree.yaml"])
    if exp.get("hotspots") is not None and len(hotspots) != exp["hotspots"]:
        raise BuildError(f"tree.yaml: {len(hotspots)} hotspots, expected {exp['hotspots']}")
    raw_rule_src, raw_rule_dst = [], []
    for ln in files["rules.csv"].splitlines()[1:]:
        f = ln.split(",")
        if len(f) == 2:
            raw_rule_src += f[0].split()
            raw_rule_dst += f[1].split()
    rep["insertion_form"] = measure_insertion_form({
        "tree_polys": [t for _, _, p in raw_nodes for t in p],
        "weights": raw_weights_tokens, "rule_sources": raw_rule_src,
        "rule_targets": raw_rule_dst, "hotspots": hotspots})
    ignored = normalise_tokens(hotspots)
    rep["ignored_tokens_from_expansion"] = len(ignored) - len(hotspots)
    expanded, polys_expanded = _expand_nodes(raw_nodes)
    rep["tree_polys_expanded"] = polys_expanded
    rep["polys_after_expansion"] = sum(len(p) for _, _, p in expanded)
    rep["back_mutations"] = _back_mutations(expanded)
    nodes, weights, polys_removed, wrows_removed = _strip_nodes(
        expanded, weights, ignored, MT_IGNORED_POSITIONS)
    rep["ignored_polys_removed"], rep["ignored_weight_rows_removed"] = polys_removed, wrows_removed
    used = {strip_suffix(t) for _, _, p in nodes for t in p}
    rep["weight_rows_not_in_tree_dropped"] = sum(1 for k in weights if k not in used)
    weights = {k: v for k, v in weights.items() if k in used}
    rep["weights"], rep["weights_stats"] = len(weights), wstats
    rep["rules"], rep["rules_malformed"] = rstats, malformed
    sets = _expected_sets(nodes)
    names = [n for n, _, _ in nodes]
    if "H" in names:
        h = sets[names.index("H")]
        lack = [m for m in MT_COMMON_H if m not in h]
        if lack:
            raise BuildError(f"common rCRS polymorphisms missing on the H path: {lack}")
        rep["common_h_polymorphisms"] = "present"
    depth = path_lengths([p for _, p, _ in nodes])
    rep["max_path_names"] = max(depth)
    if max(depth) > MT_MAX_PATH:
        raise BuildError(f"deepest mtDNA path has {max(depth)} names (> {MT_MAX_PATH})")
    multi = [t for _, _, p in nodes for t in p
             if (token := parse_token(t)) and token[1] == "ins" and len(token[2][1]) > 1]
    if multi:
        raise BuildError(f"multi-base insertion tokens remain: {multi[:10]}")
    bundle: _MtBundle = {
        "schema_version": 1, "kind": "mtdna", "tree_name": "PhyloTree Build 17.3",
        "rcrs": rcrs, "insertion_form": "per_base", "ignored": ignored,
        "ignored_positions": list(MT_IGNORED_POSITIONS), "rules": rules,
        "weights": weights, "nodes": [list(node) for node in nodes]}
    return bundle, rep


def run_mt(paths: Mapping[str, str], out_dir: str, write: bool = True) -> tuple[_MtBundle, _MtReport]:
    files = read_mt_zip(paths["phylotree_rcrs"])
    bundle, rep = build_mt(files)
    bundle["provenance"] = {
        "script": SCRIPT_VERSION,
        "sources": [provenance_entry("phylotree_rcrs", rep["nodes"], len(bundle["nodes"]))],
        "counts": {k: v for k, v in rep.items() if k != "rules_malformed"},
        "rules_malformed_skipped": rep["rules_malformed"]}
    say(f"mtDNA: {rep['nodes']} nodes, {rep['polys_before_expansion']} polys before "
        f"expansion ({rep['polys_after_expansion']} after, {rep['tree_polys_expanded']} "
        f"polys expanded), {rep['weights']} weights, {rep['rules']['used']} rules used of "
        f"{rep['rules']['rows']} rows ({rep['rules']['malformed_skipped']} malformed "
        f"skipped: {rep['rules_malformed']}), {len(bundle['ignored'])} ignored tokens "
        f"(from 13 hotspots), rcrs {len(bundle['rcrs'])} bp, root {MT_ROOT}")
    say(f"mtDNA: back-mutations {rep['back_mutations']}; insertion form "
        f"{rep['insertion_form']}; weights {rep['weights_stats']}; ignored polys removed "
        f"{rep['ignored_polys_removed']}, ignored weight rows removed "
        f"{rep['ignored_weight_rows_removed']}, weight rows not in tree dropped "
        f"{rep['weight_rows_not_in_tree_dropped']}; deepest path {rep['max_path_names']} names; "
        f"six common H polymorphisms {rep.get('common_h_polymorphisms')}")
    return bundle, rep


# ── Y readers (pure) ───────────────────────────────────────────────────────────────────
class _YFullNode(TypedDict):
    name: str
    parent: int
    snps: list[list[str]]


_YBrowse = dict[str, list[tuple[int, int, str, str]]]
_Branches = dict[int, set[tuple[str, str]]]


def read_yfull_tree(obj: object) -> list[_YFullNode]:
    """YFull JSON -> preorder [{"name", "parent", "snps": [[alias, ...], ...]}]. The root
    (empty id) is named Y-Adam. Each comma-separated entry is one SNP with `/` aliases."""
    out: list[_YFullNode] = []
    stack = [(obj, -1)]
    while stack:
        node, parent = stack.pop()
        idx = len(out)
        if not isinstance(node, dict):
            raise BuildError(f"YFull tree node {idx} is not an object")
        label, entries = node.get("id") or "", node.get("snps") or ""
        if not isinstance(label, str) or not isinstance(entries, str):
            raise BuildError(f"YFull tree node {idx} has invalid id or snps")
        name = label.strip() or Y_ROOT_NAME
        snps = []
        for entry in entries.split(","):
            aliases = [a.strip() for a in entry.split("/") if a.strip()]
            if aliases:
                snps.append(aliases)
        out.append({"name": name, "parent": parent, "snps": snps})
        children = node.get("children") or []
        if not isinstance(children, list):
            raise BuildError(f"YFull tree node {idx} has invalid children")
        for child in reversed(children):
            stack.append((child, idx))
    return out


def check_yfull_version(text: str) -> str:
    found = (text or "").strip()
    if found != SOURCES["yfull_tree"]["version"]:
        raise BuildError(f"YFull tree version is {found!r}, SOURCES pins "
                         f"{SOURCES['yfull_tree']['version']!r}")
    return found


def read_ybrowse_csv(text_or_fh: str | Iterable[str]) -> tuple[_YBrowse, int]:
    """YBrowse CSV -> {name: [(start, end, anc, der)]} for every row (Name and ID)."""
    fh = io.StringIO(text_or_fh) if isinstance(text_or_fh, str) else text_or_fh
    out: _YBrowse = {}
    n = 0
    for row in csv.DictReader(fh):
        n += 1
        try:
            rec = (int(row["start"]), int(row["end"]), (row["allele_anc"] or "").strip().upper(),
                   (row["allele_der"] or "").strip().upper())
        except (KeyError, ValueError):
            continue
        for nm in {(row.get("Name") or "").strip(), (row.get("ID") or "").strip()}:
            if nm and rec not in out.setdefault(nm, []):
                out[nm].append(rec)
    return out, n


def read_mask_bed(text: str) -> list[list[int]]:
    """BED (0-based half-open) -> 1-based inclusive [[start, end]]."""
    out = []
    for ln in text.splitlines():
        f = ln.split()
        if len(f) >= 3 and f[0].lower().lstrip("chr") in ("y",):
            out.append([int(f[1]) + 1, int(f[2])])
    out.sort()
    return out


def read_poznik_branch_rows(texts: Iterable[str]) -> tuple[_Branches, int]:
    """snps.unpolarized.*.txt -> ({pos: {(anc, der), ...}}, incompatible row count).

    D21: the file's own column 5 is "Dot (.) if compatible, otherwise x" (0.README.txt), and
    the README adds that SNPs separating the root are "arbitrarily assigned ... regardless of
    polarity". A row marked `x` is one the published tree calls incompatible, so it confirms
    nothing: only `.` rows are read. 4,425 of the 84,682 rows are `x`."""
    out: _Branches = {}
    incompatible = 0
    for text in texts:
        for ln in text.splitlines():
            f = ln.split()
            if len(f) >= 5 and f[1].isdigit():
                if f[4] != ".":
                    incompatible += 1
                    continue
                out.setdefault(int(f[1]), set()).add((f[2].upper(), f[3].upper()))
    return out, incompatible


def read_poznik_ancestral(text: str) -> dict[int, str]:
    out = {}
    for ln in text.splitlines():
        f = ln.split()
        if len(f) >= 2 and f[0].isdigit():
            out[int(f[0])] = f[1].upper()
    return out


def _read_member(tf: tarfile.TarFile, member: tarfile.TarInfo) -> str:
    stream = tf.extractfile(member)
    if stream is None:
        raise BuildError(f"{member.name} is not a readable file")
    with stream:
        return stream.read().decode("ascii")


def read_poznik_tar(path: str) -> tuple[list[str], str]:
    branch_texts, anc_text = [], None
    with tarfile.open(path, "r:gz") as tf:
        for m in tf.getmembers():
            base = os.path.basename(m.name)
            if "/subset.with.5x+.coverage/" in m.name or base.startswith("._"):
                continue
            if re.fullmatch(r"snps\.unpolarized\.[a-z0-9]+\.txt", base):
                branch_texts.append(_read_member(tf, m))
            elif base == "snps.global.ancestral.alleles.txt":
                anc_text = _read_member(tf, m)
    if not branch_texts or anc_text is None:
        raise BuildError(f"{path}: snps.unpolarized.*.txt or snps.global.ancestral.alleles.txt "
                         "not found")
    return branch_texts, anc_text


def read_fasta_gz(path: str) -> bytes:
    with gzip.open(path, "rb") as fh:
        head = fh.readline()
        if not head.startswith(b">"):
            raise BuildError(f"{path}: not FASTA")
        return fh.read().replace(b"\n", b"").replace(b"\r", b"").upper()


# ── Y build (pure on parsed inputs) ────────────────────────────────────────────────────
def _confirm(
    pos: int, anc: str, der: str, ref: str, branch: _Branches, ancestral: Mapping[int, str],
) -> tuple[str, None] | tuple[None, str]:
    """-> ('poznik_branch' | 'poznik_ancestral+reference', None) or (None, filter name).

    D21: a branch row is read as confirmation of the **derived** allele only when Poznik's
    own global ancestral-allele list agrees on which allele is ancestral. The branch files
    are unpolarized (their README says root-split SNPs are assigned regardless of polarity),
    and 42 of the markers shipped before this fix had a global ancestral allele of `.`, so
    the derived allele was not confirmed by Poznik at all."""
    rows = branch.get(pos)
    if rows:
        if not all(r == (anc, der) for r in rows):
            return None, "poznik_disagrees"
        if ancestral.get(pos) != anc:
            return None, "poznik_polarity_unconfirmed"
        return "poznik_branch", None
    if ref in (anc, der) and ancestral.get(pos) == anc:
        return "poznik_ancestral+reference", None
    return None, "not_confirmed"


def _children(parents: list[int]) -> list[list[int]]:
    ch: list[list[int]] = [[] for _ in parents]
    for i, p in enumerate(parents):
        if p >= 0:
            ch[p].append(i)
    return ch


def _keep_with_reportable(parents: list[int], reportable: list[bool]) -> list[bool]:
    """Nodes that are reportable or have a reportable descendant (root always kept)."""
    keep = list(reportable)
    for i in range(len(parents) - 1, -1, -1):   # preorder: children after parents
        if keep[i] and parents[i] >= 0:
            keep[parents[i]] = True
    keep[0] = True
    return keep


def _dead_ends(
    i: int, children: list[list[int]], counts: list[tuple[int, int, int]],
) -> Iterator[int]:
    """Look through transparent nodes, yielding only the walk's rejected children."""
    for child in children[i]:
        d, a, _ = counts[child]
        if d == 0 and a == 0:
            yield from _dead_ends(child, children, counts)
        elif not (d >= 1 and d > a):
            yield child


def reference_walk(
    nodes: list[YNode[int]], states: Mapping[int, MarkerState],
) -> tuple[YWalk, set[int]]:
    """Treat the GRCh37 reference as a sample and walk it with the run-time `place_y`.
    Repair loop (plan.md Deviations): when the walk stops at a node one of whose children
    is a dead end (reference ancestral, a >= 1 and d <= a) although that child's subtree
    below it holds more reference-derived markers than the child's own ancestral ones, the
    child's reference-ancestral markers are anomalies on the reference's own lineage (the
    research's M173 case); they are masked and the walk is rerun. Without this, one such
    marker near the root (a lone confirmed A0-T marker) stops the walk at the root and the
    check never reaches the markers it exists to catch.
    -> (final place_y result, set of repaired marker keys)."""
    parents = [n["parent"] for n in nodes]
    children = _children(parents)
    derived_below = [0] * len(nodes)          # reference-derived markers strictly below
    own_d = [sum(1 for k in n["markers"] if states.get(k) == "derived") for n in nodes]
    for i in range(len(nodes) - 1, 0, -1):
        derived_below[parents[i]] += derived_below[i] + own_d[i]
    st = dict(states)
    repaired: set[int] = set()
    while True:
        walk = place_y(nodes, st)
        counts = walk["counts"]

        stop = walk["walked_path"][-1]
        fix = [c for c in _dead_ends(stop, children, counts) if derived_below[c] > counts[c][1]]
        if not fix:
            return walk, repaired
        c = max(fix, key=lambda c: (derived_below[c], -c))
        for k in nodes[c]["markers"]:
            if st.get(k) == "ancestral":
                st[k] = "no_call"
                repaired.add(k)


class _Candidate(TypedDict):
    name: str
    aliases: list[str]
    pos: int
    end: int
    anc: str
    der: str
    node: int


class _Confirmed(TypedDict):
    name: str
    aliases: list[str]
    pos: int
    ref: str
    anc: str
    der: str
    node: int
    confirmed_by: str


class _EmittedNode(YNode[str]):
    id: int


class _YBundle(TypedDict):
    schema_version: int
    kind: str
    build: str
    tree_name: str
    callable_mask: list[list[int]]
    nodes: list[_EmittedNode]
    markers: list[_Confirmed]
    provenance: NotRequired[dict[str, object]]


class _YReport(TypedDict):
    tree_nodes_in: int
    snp_entries_in: int
    drops: dict[str, int]
    size_pruned: int
    size_pruned_markers: int
    nodes: int
    reportable_nodes: int
    markers: int
    markers_by_confirmed_by: dict[str, int]
    max_path_steps: int
    reference_placement: str | None
    reference_placement_in_bundle: str | None
    reference_walked_path_nodes: int
    cross_check: dict[str, float | None]


def _y_candidates(
    tree_nodes: list[_YFullNode], ybrowse: _YBrowse, mask: list[list[int]], drops: dict[str, int],
) -> list[_Candidate]:
    # 1-2: join on every alias; one name at several positions -> ambiguous
    cands: list[_Candidate] = []
    for ni, nd in enumerate(tree_nodes):
        for aliases in nd["snps"]:
            recs = []
            for a in aliases:
                for r in ybrowse.get(a, []):
                    if r not in recs:
                        recs.append(r)
            if not recs:
                drops["no_ybrowse_record"] += 1
                continue
            if len(recs) > 1:
                drops["ambiguous_alias_or_position"] += 1
                continue
            start, end, anc, der = recs[0]
            cands.append({"name": aliases[0], "aliases": aliases[1:], "pos": start,
                          "end": end, "anc": anc, "der": der, "node": ni})
    # Resolve duplicate positions before filtering alleles or the mask.
    counts = Counter(c["pos"] for c in cands)
    stage = []
    for c in cands:
        if counts[c["pos"]] > 1:
            drops["ambiguous_alias_or_position"] += 1
        elif (len(c["anc"]) != 1 or len(c["der"]) != 1 or c["anc"] not in "ACGT"
                or c["der"] not in "ACGT" or c["anc"] == c["der"] or c["end"] != c["pos"]):
            drops["not_snv"] += 1
        elif not in_mask(c["pos"], mask):
            drops["outside_mask"] += 1
        else:
            stage.append(c)
    return stage


def _confirm_candidates(
    stage: list[_Candidate], branch: _Branches, ancestral: Mapping[int, str],
    refseq: bytes, drops: dict[str, int],
) -> tuple[list[_Confirmed], dict[str, float | None]]:
    """Measure agreement over all in-mask candidates before rejecting mismatches."""
    in_mask_candidates = len(stage)
    with_poznik_row = sum(1 for c in stage if c["pos"] in branch)
    poznik_agree = sum(1 for c in stage if c["pos"] in branch
                       and all(r == (c["anc"], c["der"]) for r in branch[c["pos"]]))
    poznik_polarity_agree = sum(1 for c in stage if c["pos"] in branch   # D21
                                and all(r == (c["anc"], c["der"]) for r in branch[c["pos"]])
                                and ancestral.get(c["pos"]) == c["anc"])
    confirmed: list[_Confirmed] = []
    for c in stage:
        pos = c["pos"]
        ref = chr(refseq[pos - 1]) if 0 < pos <= len(refseq) else "N"
        if ref not in (c["anc"], c["der"]):
            drops["reference_base_matches_neither_allele"] += 1
            continue
        tier, why = _confirm(c["pos"], c["anc"], c["der"], ref, branch, ancestral)
        if tier is None:
            assert why is not None
            drops[why] += 1
            continue
        confirmed.append({"name": c["name"], "aliases": c["aliases"], "pos": pos,
                          "ref": ref, "anc": c["anc"], "der": c["der"], "node": c["node"],
                          "confirmed_by": tier})
    return confirmed, {
        "in_mask_candidates": in_mask_candidates,
        "with_poznik_branch_row": with_poznik_row,
        "poznik_pos_anc_der_agree": poznik_agree,
        "poznik_anc_der_and_polarity_agree": poznik_polarity_agree,
        "agreement_rate_among_poznik_matched": round(poznik_agree / with_poznik_row, 4)
        if with_poznik_row else None,
        "confirmed_a_or_b": len(confirmed),
        "confirmed_rate_among_in_mask": round(len(confirmed) / in_mask_candidates, 4)
        if in_mask_candidates else None}


def _group_markers(
    tree_nodes: list[_YFullNode], markers: list[_Confirmed],
) -> list[list[_Confirmed]]:
    per_node: list[list[_Confirmed]] = [[] for _ in tree_nodes]
    for marker in markers:
        per_node[marker["node"]].append(marker)
    return per_node


def _reference_states(markers: list[_Confirmed]) -> dict[int, MarkerState]:
    return {m["pos"]: "derived" if m["ref"] == m["der"] else "ancestral" for m in markers}


def _reference_filter(
    tree_nodes: list[_YFullNode], confirmed: list[_Confirmed], drops: dict[str, int],
) -> tuple[list[_Confirmed], str | None, int]:
    # 6: reference as a sample, provisional reportable flags (>= 3 confirmed markers)
    per_node = _group_markers(tree_nodes, confirmed)
    walk_nodes: list[YNode[int]] = [
        {"name": nd["name"], "parent": nd["parent"],
         "reportable": len(per_node[i]) >= Y_MIN_REPORTABLE_MARKERS,
         "markers": [c["pos"] for c in per_node[i]]}
        for i, nd in enumerate(tree_nodes)]
    states = _reference_states(confirmed)
    walk, repaired = reference_walk(walk_nodes, states)
    on_path = set(walk["walked_path"])
    survivors = []
    for c in confirmed:
        if c["pos"] in repaired or (c["node"] in on_path and c["ref"] == c["anc"]):
            drops["reference_path_inconsistent"] += 1
            states.pop(c["pos"])
        else:
            survivors.append(c)
    # the reference's placement once the inconsistent markers are gone (before pruning)
    after = place_y(walk_nodes, states)["result"]
    ref_node = tree_nodes[after]["name"] if after is not None else None
    return survivors, ref_node, len(walk["walked_path"])


def _prune_y(
    tree_nodes: list[_YFullNode], survivors: list[_Confirmed], mask: list[list[int]],
    lim: Mapping[str, int], drops: dict[str, int],
) -> tuple[_YBundle, int, int, int]:
    # 7: prune (D4): reportable = >= 3 markers; keep pass-through ancestors only
    parents = [nd["parent"] for nd in tree_nodes]
    per_node = _group_markers(tree_nodes, survivors)
    reportable = [len(m) >= Y_MIN_REPORTABLE_MARKERS for m in per_node]
    size_pruned = 0
    keep = _keep_with_reportable(parents, reportable)
    drops["node_too_thin"] = sum(len(per_node[i]) for i in range(len(parents)) if not keep[i])
    bundle, n_markers, n_rep, new_idx = _emit_y(tree_nodes, parents, per_node, reportable,
                                                keep, mask)

    def check_min(n_rep: int, n_markers: int) -> None:
        if n_rep < lim["min_nodes"] or n_markers < lim["min_markers"]:
            raise BuildError(f"Y bundle below its minimums: {n_rep} reportable nodes (min "
                             f"{lim['min_nodes']}), {n_markers} markers (min "
                             f"{lim['min_markers']})")

    check_min(n_rep, n_markers)
    size = len(dumps(bundle)) + Y_PROVENANCE_RESERVE
    if size > lim["max_bytes"]:
        # Size pruning (spec): remove whole reportable leaf nodes (no reportable descendant)
        # in ascending marker-count order, re-pruning pass-through nodes, until it fits or a
        # minimum would be crossed. Per-node byte costs come from the full emission.
        import heapq
        cost = [0] * len(parents)
        for orig, ni in new_idx.items():
            cost[orig] = len(dumps(bundle["nodes"][ni])) + 1
        mcost: dict[int, int] = {}
        for m in bundle["markers"]:
            mcost[m["node"]] = mcost.get(m["node"], 0) + len(dumps(m)) + 1
        for orig, ni in new_idx.items():
            cost[orig] += mcost.get(ni, 0)
        rep_count = [1 if r else 0 for r in reportable]
        for i in range(len(parents) - 1, 0, -1):
            rep_count[parents[i]] += rep_count[i]
        heap = [(len(per_node[i]), -i) for i in range(len(parents))
                if reportable[i] and rep_count[i] == 1]
        heapq.heapify(heap)
        est, est_rep, est_markers = size, n_rep, n_markers
        while True:
            while est > lim["max_bytes"]:
                while heap:
                    _, neg = heapq.heappop(heap)
                    v = -neg
                    if reportable[v] and rep_count[v] == 1:
                        break
                else:
                    raise BuildError("Y bundle too large and nothing left to prune")
                reportable[v] = False
                size_pruned += 1
                est_rep -= 1
                u = v
                while u >= 0:
                    rep_count[u] -= 1
                    if rep_count[u] == 0 and u != 0:
                        est -= cost[u]
                        est_markers -= len(per_node[u])
                    elif reportable[u] and rep_count[u] == 1:
                        heapq.heappush(heap, (len(per_node[u]), -u))
                    u = parents[u]
                check_min(est_rep, est_markers)
            keep = _keep_with_reportable(parents, reportable)
            bundle, n_markers, n_rep, new_idx = _emit_y(tree_nodes, parents, per_node,
                                                        reportable, keep, mask)
            check_min(n_rep, n_markers)
            est = len(dumps(bundle)) + Y_PROVENANCE_RESERVE
            if est <= lim["max_bytes"]:
                break
    return bundle, n_markers, n_rep, size_pruned


def _verify_y(bundle: _YBundle) -> tuple[str | None, int]:
    """Reconstruct the emitted tree by position and check the response-size bound."""
    final_nodes: list[YNode[int]] = [
        {"name": nd["name"], "parent": nd["parent"], "reportable": nd["reportable"],
         "markers": []} for nd in bundle["nodes"]]
    for m in bundle["markers"]:
        final_nodes[m["node"]]["markers"].append(m["pos"])
    fwalk = place_y(final_nodes, _reference_states(bundle["markers"]))
    ref_in_bundle = (bundle["nodes"][fwalk["result"]]["name"]
                     if fwalk["result"] is not None else None)
    max_steps = max_emitted_steps([nd["parent"] for nd in bundle["nodes"]],
                                  [len(nd["markers"]) for nd in bundle["nodes"]],
                                  [nd["reportable"] for nd in bundle["nodes"]])
    if max_steps * Y_STEP_MAX_CHARS > Y_PATH_MAX_CHARS:
        raise BuildError(f"max_path_steps {max_steps} * {Y_STEP_MAX_CHARS} > {Y_PATH_MAX_CHARS}")
    return ref_in_bundle, max_steps


def build_y(
    tree_nodes: list[_YFullNode], ybrowse: _YBrowse, mask: list[list[int]],
    branch: _Branches, ancestral: Mapping[int, str], refseq: bytes,
    limits: Mapping[str, int] | None = None,
) -> tuple[_YBundle, _YReport]:
    """Join, filter, confirm, check against the reference path, prune. Pure.
    `refseq` is a bytes-like GRCh37 chrY (index pos-1). -> (bundle, report)."""
    lim = {"min_nodes": Y_BUILD_MIN_REPORTABLE_NODES, "min_markers": Y_BUILD_MIN_MARKERS,
           "max_bytes": Y_BUNDLE_MAX_BYTES}
    lim.update(limits or {})
    drops = {f: 0 for f in Y_FILTERS}
    if len(mask) != Y_MASK_INTERVALS and not (limits or {}).get("any_mask"):
        raise BuildError(f"callable mask has {len(mask)} intervals, expected {Y_MASK_INTERVALS}")

    stage = _y_candidates(tree_nodes, ybrowse, mask, drops)
    confirmed, cross_check = _confirm_candidates(stage, branch, ancestral, refseq, drops)
    survivors, ref_node, walked = _reference_filter(tree_nodes, confirmed, drops)
    bundle, n_markers, n_rep, size_pruned = _prune_y(tree_nodes, survivors, mask, lim, drops)
    size_pruned_markers = len(survivors) - drops["node_too_thin"] - n_markers
    ref_in_bundle, max_steps = _verify_y(bundle)
    by_tier: dict[str, int] = {}
    for m in bundle["markers"]:
        by_tier[m["confirmed_by"]] = by_tier.get(m["confirmed_by"], 0) + 1
    rep: _YReport = {
        "tree_nodes_in": len(tree_nodes),
        "snp_entries_in": sum(len(nd["snps"]) for nd in tree_nodes),
        "drops": drops, "size_pruned": size_pruned,
        "size_pruned_markers": size_pruned_markers, "nodes": len(bundle["nodes"]),
        "reportable_nodes": n_rep, "markers": n_markers, "markers_by_confirmed_by": by_tier,
        "max_path_steps": max_steps, "reference_placement": ref_node,
        "reference_placement_in_bundle": ref_in_bundle,
        "reference_walked_path_nodes": walked,
        "cross_check": cross_check}
    bundle["provenance"] = {"counts": rep, "max_path_steps": max_steps}
    return bundle, rep


def _emit_y(
    tree_nodes: list[_YFullNode], parents: list[int], per_node: list[list[_Confirmed]],
    reportable: list[bool], keep: list[bool], mask: list[list[int]],
) -> tuple[_YBundle, int, int, dict[int, int]]:
    new_idx: dict[int, int] = {}
    nodes: list[_EmittedNode] = []
    markers: list[_Confirmed] = []
    for i in range(len(tree_nodes)):
        if not keep[i]:
            continue
        new_idx[i] = len(nodes)
        ms = sorted(per_node[i], key=lambda c: c["pos"])
        nodes.append({"id": len(nodes), "name": tree_nodes[i]["name"],
                      "parent": new_idx[parents[i]] if parents[i] >= 0 else -1,
                      "reportable": bool(reportable[i]), "markers": [c["name"] for c in ms]})
        for c in ms:
            markers.append({"name": c["name"], "aliases": c["aliases"], "pos": c["pos"],
                            "ref": c["ref"], "anc": c["anc"], "der": c["der"],
                            "node": new_idx[i], "confirmed_by": c["confirmed_by"]})
    bundle: _YBundle = {
        "schema_version": 1, "kind": "ydna", "build": "GRCh37",
        "tree_name": f"YFull YTree {SOURCES['yfull_tree']['version']}",
        "callable_mask": mask, "nodes": nodes, "markers": markers}
    return bundle, len(markers), sum(1 for n in nodes if n["reportable"]), new_idx


def run_y(paths: Mapping[str, str]) -> tuple[_YBundle, _YReport]:
    with open(paths["yfull_version"], encoding="utf-8") as fh:
        check_yfull_version(fh.read())
    with open(paths["yfull_tree"], encoding="utf-8") as fh:
        tree_nodes = read_yfull_tree(json.load(fh))
    with open(paths["ybrowse_snps"], encoding="utf-8", newline="") as fh:
        ybrowse, yb_rows = read_ybrowse_csv(fh)
    with open(paths["poznik_mask"], encoding="ascii") as fh:
        mask = read_mask_bed(fh.read())
    branch_texts, anc_text = read_poznik_tar(paths["poznik_1000y"])
    branch, incompatible = read_poznik_branch_rows(branch_texts)
    ancestral = read_poznik_ancestral(anc_text)
    refseq = read_fasta_gz(paths["ensembl_chry"])
    say(f"Y inputs: {len(tree_nodes)} YFull nodes, {yb_rows} YBrowse rows, {len(mask)} mask "
        f"intervals ({sum(e - s + 1 for s, e in mask)} bp), {len(branch)} Poznik branch "
        f"positions ({incompatible} rows skipped as incompatible with the published tree, "
        f"column 5 'x'), {len(ancestral)} Poznik ancestral positions "
        f"({sum(1 for v in ancestral.values() if v == '.')} with no ancestral allele), "
        f"chrY {len(refseq)} bp")
    bundle, rep = build_y(tree_nodes, ybrowse, mask, branch, ancestral, refseq)
    for name in bundle["markers"]:
        if len(name["name"]) > Y_MARKER_NAME_MAX:
            raise BuildError(f"marker name longer than {Y_MARKER_NAME_MAX}: {name['name']}")
    n_branch_rows = sum(len(v) for v in branch.values())  # provenance follows
    bundle["provenance"] = {
        "script": SCRIPT_VERSION, "max_path_steps": rep["max_path_steps"], "counts": rep,
        "sources": [
            provenance_entry("yfull_tree", rep["tree_nodes_in"], rep["nodes"]),
            provenance_entry("yfull_version", 1, 1),
            provenance_entry("ybrowse_snps", yb_rows, rep["markers"]),
            provenance_entry("poznik_mask", len(mask), len(mask)),
            provenance_entry("poznik_1000y", n_branch_rows + len(ancestral),
                             rep["markers"]),
            provenance_entry("ensembl_chry", 1, 1)]}
    say(f"Y: {rep['nodes']} nodes ({rep['reportable_nodes']} reportable), {rep['markers']} "
        f"markers {rep['markers_by_confirmed_by']}; drops {rep['drops']}; size_pruned "
        f"{rep['size_pruned']}; max_path_steps {rep['max_path_steps']}")
    say(f"Y: GRCh37 reference places at {rep['reference_placement']} before pruning "
        f"(walked {rep['reference_walked_path_nodes']} nodes) and at "
        f"{rep['reference_placement_in_bundle']} in the shipped bundle")
    say(f"Y cross-check: {rep['cross_check']}")
    if rep["size_pruned"]:
        say(f"WARNING: size pruning removed {rep['size_pruned']} reportable nodes; the size "
            "cap, not the evidence filters, decided depth (decision D10 says it must not)")
    size = len(dumps(bundle))
    if size > Y_BUNDLE_MAX_BYTES:
        raise BuildError(f"lineage_y.json would be {size} bytes (> {Y_BUNDLE_MAX_BYTES})")
    return bundle, rep


# ── main ───────────────────────────────────────────────────────────────────────────────
def _inside_repo(path: str) -> bool:
    real, root = os.path.realpath(path), os.path.realpath(ROOT)
    return real == root or real.startswith(root + os.sep)


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--download-dir", required=True)
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--only", choices=("mt", "y", "both"), default="both")
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "mcp_server"))
    ap.add_argument("--record-hashes", action="store_true")
    try:
        args = ap.parse_args(argv)
    except SystemExit as e:
        return 2 if e.code else 0
    ddir = args.download_dir
    if _inside_repo(ddir):
        print(f"--download-dir {ddir} is inside the repository; use a scratch directory",
              file=sys.stderr)
        return 2
    try:
        os.makedirs(ddir, exist_ok=True)
    except OSError as e:
        print(f"cannot create --download-dir {ddir}: {e}", file=sys.stderr)
        return 2
    keys = part_keys(args.only)
    try:
        if args.download:
            fetch(keys, ddir)
        paths = source_paths(keys, ddir)
        actual = {k: sha256_file(p) for k, p in paths.items()}
        if args.record_hashes:
            for k in keys:
                say(f"{SOURCES[k]['file']} {actual[k]}")
            if "phylotree_rcrs" in paths:
                read_mt_zip(paths["phylotree_rcrs"])       # inner digest check
                say("phylotree inner tree.xml / weights.txt digests match the research pins")
            if "yfull_version" in paths:
                with open(paths["yfull_version"], encoding="utf-8") as fh:
                    say(f"YFull version {check_yfull_version(fh.read())}")
            say("--record-hashes: no output written")
            return 0
        for k in keys:
            check_source_hash(k, actual[k])
        outputs: dict[str, object] = {}
        if "phylotree_rcrs" in paths:
            outputs["lineage_mt.json"], _ = run_mt(paths, args.out_dir)
        if "yfull_tree" in paths:
            outputs["lineage_y.json"], _ = run_y(paths)
        check_notice(keys)
    except BuildError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    except OSError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    os.makedirs(args.out_dir, exist_ok=True)
    for name, obj in outputs.items():
        n = write_json(os.path.join(args.out_dir, name), obj)
        say(f"wrote {os.path.join(args.out_dir, name)} ({n} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
