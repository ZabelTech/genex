"""1000 Genomes phase 3 allele frequencies for the person's variants (allele-frequencies
spec). `build_allele_freq.py` writes the `variant_freq` table and its `meta` stamps into a
genome's result.sqlite; this module reads them. Other streams import `lookup_frequency`.

Imports no `tools` (tools imports this). Result columns are read by position only and the
caller's `row_factory` is never changed, so a plain-tuple or a `sqlite3.Row` connection
both work. Everything here is read-only SQL."""

from __future__ import annotations

import json
import sqlite3
from dataclasses import dataclass
from typing import TypeGuard

from .genotypes import SNV_BASES_SQL
from .sqlite_checks import has_table

# The single home of the rarity thresholds (decisions D5); lower edges are inclusive.
COMMON_MIN = 0.05
LOW_FREQ_MIN = 0.01
RARE_MIN = 0.001
POPULATIONS = ("AFR", "AMR", "EAS", "EUR", "SAS")
BANDS = ("common", "low_frequency", "rare", "very_rare")

SOURCE_LABEL = "1000 Genomes phase 3"
DEFAULT_SAMPLES = 2504
NOT_SEEN_WORDING = "not seen among {n} people in the 1000 Genomes reference set"
INDEL_CAVEAT = ("an unseen indel is often a calling artefact rather than a truly new "
                "variant")
AC_ZERO_NOTE = ("listed in the 1000 Genomes reference set but with no carriers among the "
                "{n} people after related individuals' genotypes were removed")
NOT_IN_GENOME_NOTE = ("this genome has no call for this variant; frequencies are stored "
                      "only for variants the genome carries")
NOT_BUILT_NOTE = ("allele frequencies are not built for this genome "
                  "(run build_allele_freq.py)")
NO_REFERENCE_NOTE = ("the 1000 Genomes reference set has no data for this contig "
                     "(for example chrM), so rarity cannot be judged")
UNUSABLE_NOTE = ("the reference record for this allele has missing or invalid "
                 "frequency data, so rarity cannot be judged")

_BASE_SET = set("ACGTacgt")


def unreferenced_alt_sql(col: str = "alt") -> str:
    """Unsplit, missing and symbolic ALT fields cannot be looked up as one allele."""
    return (f"({col} IS NULL OR {col} IN ('','.') OR {col} LIKE '<%' "
            f"OR instr({col},'*')>0 OR instr({col},',')>0)")


UNREFERENCED_ALT_SQL = unreferenced_alt_sql()


@dataclass(frozen=True)
class FreqState:
    contigs: frozenset[str]      # covered contigs, normalised with _chrom_key
    source: str
    samples: int
    built_at: str
    has_rejected: bool = False


def valid_rate(value: object) -> TypeGuard[int | float]:
    """The closed interval check also rejects both infinities and NaN."""
    return isinstance(value, (int, float)) and 0 <= value <= 1


def valid_counts(ac: object, an: object, af: object) -> bool:
    """Require a positive sample denominator and counts SQLite can represent."""
    return (isinstance(ac, int) and isinstance(an, int) and 0 <= ac <= an < 2**63
            and an > 0 and valid_rate(af) and (ac != 0 or af == 0))


def _chrom_key(c: object) -> str:
    """Strip a leading 'chr', map M to MT and uppercase all frequency contig names."""
    c = str(c)
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.upper()
    return "MT" if c == "M" else c


def band(af: object) -> str:
    """Only an observed rate can establish rarity. A measured zero is valid."""
    if not valid_rate(af):
        return "no_reference"
    if af >= COMMON_MIN:
        return "common"
    if af >= LOW_FREQ_MIN:
        return "low_frequency"
    if af >= RARE_MIN:
        return "rare"
    return "very_rare"


def freq_state(conn: sqlite3.Connection) -> FreqState | None:
    """The build's stamps, or None when frequencies are not built (no table, no meta, or an
    unreadable covered-contig list). May raise sqlite3.Error on a damaged database."""
    if not has_table(conn, "variant_freq"):
        return None
    meta = {r[0]: r[1] for r in conn.execute(
        "SELECT key, value FROM meta WHERE key IN ('variant_freq_contigs',"
        "'variant_freq_source','variant_freq_samples','variant_freq_built_at')")}
    try:
        contigs = json.loads(meta["variant_freq_contigs"])
        if not isinstance(contigs, list):
            return None
        keys = frozenset(_chrom_key(c) for c in contigs)
        samples = int(meta["variant_freq_samples"])
        source, built_at = meta["variant_freq_source"], meta["variant_freq_built_at"]
    except (KeyError, TypeError, ValueError):
        return None
    if samples <= 0 or not source or not built_at:
        return None
    return FreqState(keys, source, samples, built_at, has_table(conn, "variant_freq_rejected"))


def _result(status: str, **kw: object) -> dict[str, object]:
    d: dict[str, object] = {
        "status": status, "af": None, "ac": None, "an": None, "band": None,
        "populations": None, "source": None, "note": None,
    }
    d.update(kw)
    return d


def not_built_result(note: str | None = None) -> dict[str, object]:
    return _result("not_built", note=note or NOT_BUILT_NOTE)


def not_seen_sentence(samples: int) -> str:
    return NOT_SEEN_WORDING.format(n=f"{samples:,}")


def _is_snv(ref: str, alt: str) -> bool:
    return len(ref) == 1 and len(alt) == 1 and ref in _BASE_SET and alt in _BASE_SET


def _chrom_candidates(chrom: str) -> list[str]:
    c = str(chrom)
    key = _chrom_key(c)
    out = [c, "chr" + key, key]
    if key == "MT":
        out += ["chrM", "chrMT", "M", "MT"]
    return list(dict.fromkeys(out))


def lookup_frequency(
    conn: sqlite3.Connection, chrom: str, pos: int, ref: str, alt: str | None,
    state: FreqState | None = None,
) -> dict[str, object]:
    """Frequency record for the genome's own (chrom, pos, ref, alt), matched by position
    and alleles (case-insensitive), never by rsID. Always returns the eight keys
    status, af, ac, an, band, populations, source, note."""
    if state is None:
        state = freq_state(conn)
    if state is None:
        return not_built_result()
    cands = _chrom_candidates(chrom)
    ref_u, alt_u = str(ref).upper(), str(alt).upper()
    row = conn.execute(
        "SELECT v.chrom, f.variant_id, f.ac, f.an, f.af, f.afr_af, f.amr_af, f.eas_af, "
        "f.eur_af, f.sas_af, v.id FROM variants v LEFT JOIN variant_freq f ON f.variant_id=v.id "
        f"WHERE v.chrom IN ({','.join('?' * len(cands))}) AND v.pos=? "
        "AND upper(v.ref)=? AND upper(v.alt)=? ORDER BY v.id LIMIT 1",
        (*cands, int(pos), ref_u, alt_u)).fetchone()
    if row is None:
        return _result("not_in_genome", note=NOT_IN_GENOME_NOTE)
    if row[1] is not None:
        if not valid_counts(row[2], row[3], row[4]):
            return _result("no_reference", source=state.source, note=UNUSABLE_NOTE)
        pops = {p: row[5 + i] for i, p in enumerate(("AFR", "AMR", "EAS", "EUR", "SAS"))
                if valid_rate(row[5 + i])}
        note = AC_ZERO_NOTE.format(n=f"{state.samples:,}") if row[2] == 0 else None
        return _result("seen", af=row[4], ac=row[2], an=row[3], band=band(row[4]),
                       populations=pops, source=state.source, note=note)
    if state.has_rejected and conn.execute(
            "SELECT 1 FROM variant_freq_rejected WHERE variant_id=?", (row[10],)).fetchone():
        return _result("no_reference", source=state.source, note=UNUSABLE_NOTE)
    if _chrom_key(row[0]) in state.contigs and not (
            alt_u in ("", ".") or alt_u.startswith("<") or "*" in alt_u or "," in alt_u):
        note = not_seen_sentence(state.samples) + "."
        if not _is_snv(ref_u, alt_u):
            note += " " + INDEL_CAVEAT[0].upper() + INDEL_CAVEAT[1:] + "."
        return _result("not_seen", source=state.source, note=note)
    return _result("no_reference", source=state.source, note=NO_REFERENCE_NOTE)


def _band_case(col: str) -> str:
    return (f"CASE WHEN {col} IS NULL OR {col} NOT BETWEEN 0 AND 1 THEN NULL "
            f"WHEN {col}>={COMMON_MIN} THEN 0 WHEN {col}>={LOW_FREQ_MIN} THEN 1 "
            f"WHEN {col}>={RARE_MIN} THEN 2 ELSE 3 END")


def _empty_counts() -> dict[str, int]:
    return {"common": 0, "low_frequency": 0, "rare": 0, "very_rare": 0,
            "not_seen": 0, "no_reference": 0, "ac_zero": 0}


def band_counts(
    conn: sqlite3.Connection, state: FreqState | None = None,
) -> dict[str, dict[str, dict[str, int]]] | None:
    """Per-view band counts over every variants row: {"overall": {"snv": {...},
    "indel_other": {...}}, "AFR": ..., ...}; None when not built. One grouped scan."""
    if state is None:
        state = freq_state(conn)
    if state is None:
        return None
    cols = ["f.af"] + [f"f.{p.lower()}_af" for p in POPULATIONS]
    # Clean imports have no rejection table. Keep the
    # ordinary scan free of an extra join. Code 2 means unusable evidence.
    rejected = ("WHEN v.id IN (SELECT variant_id FROM variant_freq_rejected) THEN 2 "
                if state.has_rejected else "")
    sql = (f"SELECT v.chrom, (v.ref IN {SNV_BASES_SQL} AND v.alt IN {SNV_BASES_SQL}), "
           f"CASE {rejected}WHEN f.variant_id IS NULL THEN 1 "
           "WHEN typeof(f.ac)='integer' AND typeof(f.an)='integer' AND f.an>0 "
           "AND f.ac BETWEEN 0 AND f.an AND f.af BETWEEN 0 AND 1 "
           "AND (f.ac<>0 OR f.af=0) THEN 0 ELSE 2 END, COALESCE(f.ac=0, 0), "
           + ", ".join(_band_case(c) for c in cols)
           + f", {unreferenced_alt_sql('v.alt')}, COUNT(*) "
           "FROM variants v LEFT JOIN variant_freq f ON f.variant_id=v.id "
           "GROUP BY 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11")
    views = ["overall", *POPULATIONS]
    out = {v: {"snv": _empty_counts(), "indel_other": _empty_counts()} for v in views}
    for r in conn.execute(sql):
        grp = "snv" if r[1] else "indel_other"
        n = r[-1]
        for i, v in enumerate(views):
            c = out[v][grp]
            if r[2] == 1:  # no global record, so first distinguish absence from no coverage
                covered = _chrom_key(r[0]) in state.contigs and not r[10]
                c["not_seen" if covered else "no_reference"] += n
            elif r[2] == 2 or r[4 + i] is None:
                c["no_reference"] += n
            else:
                c[BANDS[r[4 + i]]] += n
                if i == 0 and r[3]:
                    c["ac_zero"] += n
    return out
