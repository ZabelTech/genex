"""1000 Genomes phase 3 allele frequencies for the person's variants (allele-frequencies
spec). `build_allele_freq.py` writes the `variant_freq` table and its `meta` stamps into a
genome's result.sqlite; this module reads them. Other streams import `lookup_frequency`.

Imports no `tools` (tools imports this). Result columns are read by position only and the
caller's `row_factory` is never changed, so a plain-tuple or a `sqlite3.Row` connection
both work. Everything here is read-only SQL."""

from __future__ import annotations

import json
from dataclasses import dataclass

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

# Same single-base rule as tools._BASES (tools cannot be imported here).
_BASES = "('A','C','G','T','a','c','g','t')"
_BASE_SET = set("ACGTacgt")


def unreferenced_alt_sql(col="alt") -> str:
    """SQL true for a symbolic (`<...>`) or `*` ALT: the reference set carries no data for
    such alleles, so they are `no_reference`, never `not_seen`."""
    return f"({col} LIKE '<%' OR instr({col},'*')>0)"


UNREFERENCED_ALT_SQL = unreferenced_alt_sql()


@dataclass(frozen=True)
class FreqState:
    contigs: frozenset      # covered contigs, normalised with _chrom_key
    source: str
    samples: int
    built_at: str | None


def _chrom_key(c) -> str:
    """Drop a leading 'chr' (any case); M is MT. Local, deliberately not tools._norm_chrom."""
    c = str(c)
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.upper()
    return "MT" if c == "M" else c


def _has_table(conn, name) -> bool:
    return conn.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?",
                        (name,)).fetchone() is not None


def band(af) -> str:
    """Rarity band of an allele frequency; None (a missing value) is very_rare."""
    if af is None:
        return "very_rare"
    if af >= COMMON_MIN:
        return "common"
    if af >= LOW_FREQ_MIN:
        return "low_frequency"
    if af >= RARE_MIN:
        return "rare"
    return "very_rare"


def freq_state(conn) -> FreqState | None:
    """The build's stamps, or None when frequencies are not built (no table, no meta, or an
    unreadable covered-contig list). May raise sqlite3.Error on a damaged database."""
    if not _has_table(conn, "variant_freq") or not _has_table(conn, "meta"):
        return None
    meta = {r[0]: r[1] for r in conn.execute(
        "SELECT key, value FROM meta WHERE key IN ('variant_freq_contigs',"
        "'variant_freq_source','variant_freq_samples','variant_freq_built_at')")}
    try:
        contigs = json.loads(meta["variant_freq_contigs"])
        if not isinstance(contigs, list):
            return None
        keys = frozenset(_chrom_key(c) for c in contigs)
    except (KeyError, TypeError, ValueError):
        return None
    try:
        samples = int(meta.get("variant_freq_samples"))
    except (TypeError, ValueError):
        samples = DEFAULT_SAMPLES
    return FreqState(keys, meta.get("variant_freq_source") or SOURCE_LABEL, samples,
                     meta.get("variant_freq_built_at"))


def _result(status, **kw) -> dict:
    d = {"status": status, "af": None, "ac": None, "an": None, "band": None,
         "populations": None, "source": None, "note": None}
    d.update(kw)
    return d


def not_built_result(note: str | None = None) -> dict:
    return _result("not_built", note=note or NOT_BUILT_NOTE)


def not_seen_sentence(samples) -> str:
    return NOT_SEEN_WORDING.format(n=f"{samples:,}")


def _is_snv(ref, alt) -> bool:
    return len(ref) == 1 and len(alt) == 1 and ref in _BASE_SET and alt in _BASE_SET


def _chrom_candidates(chrom) -> list:
    c = str(chrom)
    key = _chrom_key(c)
    out = [c, "chr" + key, key]
    if key == "MT":
        out += ["chrM", "chrMT", "M", "MT"]
    return list(dict.fromkeys(out))


def lookup_frequency(conn, chrom, pos, ref, alt, state: FreqState | None = None) -> dict:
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
        "f.eur_af, f.sas_af FROM variants v LEFT JOIN variant_freq f ON f.variant_id=v.id "
        f"WHERE v.chrom IN ({','.join('?' * len(cands))}) AND v.pos=? "
        "AND upper(v.ref)=? AND upper(v.alt)=? ORDER BY v.id LIMIT 1",
        (*cands, int(pos), ref_u, alt_u)).fetchone()
    if row is None:
        return _result("not_in_genome", note=NOT_IN_GENOME_NOTE)
    if row[1] is not None:
        pops = {p: row[5 + i] for i, p in enumerate(("AFR", "AMR", "EAS", "EUR", "SAS"))
                if row[5 + i] is not None}
        note = AC_ZERO_NOTE.format(n=f"{state.samples:,}") if row[2] == 0 else None
        return _result("seen", af=row[4], ac=row[2], an=row[3], band=band(row[4]),
                       populations=pops, source=state.source, note=note)
    if _chrom_key(row[0]) in state.contigs and not (
            alt_u.startswith("<") or "*" in alt_u):
        note = not_seen_sentence(state.samples) + "."
        if not _is_snv(ref_u, alt_u):
            note += " " + INDEL_CAVEAT[0].upper() + INDEL_CAVEAT[1:] + "."
        return _result("not_seen", source=state.source, note=note)
    return _result("no_reference", source=state.source, note=NO_REFERENCE_NOTE)


def _band_case(col) -> str:
    return (f"CASE WHEN {col}>={COMMON_MIN} THEN 0 WHEN {col}>={LOW_FREQ_MIN} THEN 1 "
            f"WHEN {col}>={RARE_MIN} THEN 2 ELSE 3 END")


def _empty_counts() -> dict:
    return {"common": 0, "low_frequency": 0, "rare": 0, "very_rare": 0,
            "not_seen": 0, "no_reference": 0, "ac_zero": 0}


def band_counts(conn, state: FreqState | None = None) -> dict | None:
    """Per-view band counts over every variants row: {"overall": {"snv": {...},
    "indel_other": {...}}, "AFR": ..., ...}; None when not built. One grouped scan."""
    if state is None:
        state = freq_state(conn)
    if state is None:
        return None
    cols = ["f.af"] + [f"f.{p.lower()}_af" for p in POPULATIONS]
    sql = (f"SELECT v.chrom, (v.ref IN {_BASES} AND v.alt IN {_BASES}), "
           "f.variant_id IS NULL, COALESCE(f.ac=0, 0), "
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
            if r[2]:
                covered = _chrom_key(r[0]) in state.contigs and not r[10]
                c["not_seen" if covered else "no_reference"] += n
            else:
                c[BANDS[r[4 + i]]] += n
                if i == 0 and r[3]:
                    c["ac_zero"] += n
    return out
