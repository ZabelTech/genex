"""Read-only aggregation and validation of version 4 genome summary statistics.

The builder stores the grouped counts as JSON. Request handlers can fold either
the validated cache or a live scan with their own response wording. Connections
used for aggregation and metadata reads must return sqlite3.Row objects.
"""

import json
import re
import sqlite3
from typing import NotRequired, TypedDict, cast

from . import frequencies, variant_identity
from .coverage import chrom_key
from .genotypes import SNV_BASES_SQL
from .schemas import CallQualityStats, VariantCounts

STATS_VERSION = 4       # v3 counted submitted IDs as catalog matches
PAR_GRCH37 = {"X": ((60001, 2699520), (154931044, 155260560)),
              "Y": ((10001, 2649520), (59034050, 59363566))}
HET = "('0/1','1/0','0|1','1|0')"
HAP = ("gt IS NOT NULL AND gt NOT IN ('','.') "
       "AND instr(gt,'/')=0 AND instr(gt,'|')=0")


class _ChromStats(TypedDict):
    n: int
    snv: int
    ti: int
    het: int
    homalt: int
    homref: int
    hap: int
    norsid: int
    dp_sum: int
    dp_n: int
    gq_sum: int
    gq_n: int
    chrom: str
    par: dict[str, int] | None


class VariantStats(TypedDict):
    stats_version: int
    row_count: int
    chroms: list[_ChromStats]
    frequency: NotRequired[dict[str, dict[str, dict[str, int]]] | None]
    freq_built_at: NotRequired[str | None]


def single_copy(chrom: object, pos: int) -> bool:
    """Whether one allele can be a complete call here: chrM, and X and Y outside the PAR."""
    key = chrom_key(chrom)
    return key == "MT" or key in PAR_GRCH37 and not any(
        lo <= pos <= hi for lo, hi in PAR_GRCH37[key])


def variant_stats(conn: sqlite3.Connection) -> VariantStats:
    """Aggregate JSON-safe statistics with a grouped scan and indexed PAR queries."""
    snv = f"ref IN {SNV_BASES_SQL} AND alt IN {SNV_BASES_SQL}"
    missing = (f"SUM(CASE WHEN {variant_identity.MATCHED} THEN 0 ELSE 1 END)"
                if variant_identity.catalog_bundle(conn) else "COUNT(*)")
    sql = ("SELECT chrom, COUNT(*) n, "
           f"SUM({snv}) snv, "
           f"SUM(upper(ref||alt) IN ('AG','GA','CT','TC') AND {snv}) ti, "
           f"SUM(gt IN {HET}) het, SUM(gt IN ('1/1','1|1')) homalt, "
           f"SUM(gt IN ('0/0','0|0')) homref, SUM({HAP}) hap, "
           f"{missing} norsid"
           ", SUM(dp) dp_sum, COUNT(dp) dp_n, SUM(gq) gq_sum, COUNT(gq) gq_n"
           " FROM variants GROUP BY chrom")
    chroms: list[_ChromStats] = []
    for r in conn.execute(sql):
        d = {k: (r[k] or 0) for k in r.keys() if k != "chrom"}
        d["chrom"] = r["chrom"]
        d["par"] = None
        key = chrom_key(r["chrom"]).upper()
        if key in PAR_GRCH37:
            par = {"n": 0, "het": 0, "homalt": 0, "hap": 0}
            for lo, hi in PAR_GRCH37[key]:
                q = conn.execute(
                    f"SELECT COUNT(*), SUM(gt IN {HET}), SUM(gt IN ('1/1','1|1')), "
                    f"SUM({HAP}) FROM variants WHERE chrom=? AND pos BETWEEN ? AND ?",
                    (r["chrom"], lo, hi)).fetchone()
                for k, v in zip(("n", "het", "homalt", "hap"), q, strict=True):
                    par[k] += v or 0
            d["par"] = par
        chroms.append(cast(_ChromStats, d))
    freq, freq_built_at = None, None
    try:                      # a missing or damaged variant_freq must not fail the stats
        fstate = frequencies.freq_state(conn)
        if fstate is not None:
            freq, freq_built_at = frequencies.band_counts(conn, fstate), fstate.built_at
    except sqlite3.Error:
        freq, freq_built_at = None, None
    return {"stats_version": STATS_VERSION, "row_count": sum(c["n"] for c in chroms),
            "chroms": chroms,
            "frequency": freq, "freq_built_at": freq_built_at}


def fold_stats(
    stats: VariantStats, *, no_rsid_note: str,
) -> tuple[VariantCounts, dict[str, int], CallQualityStats]:
    """Fold stored or live statistics into variant counts, sex-check inputs and quality."""
    t = {k: 0 for k in ("n", "snv", "ti", "het", "homalt", "homref", "hap", "norsid",
                        "dp_sum", "dp_n", "gq_sum", "gq_n")}
    cls = {"A": 0, "X": 0, "Y": 0, "M": 0, "O": 0}
    sx = {"x_rows": 0, "x_n": 0, "x_het": 0, "x_homalt": 0, "x_hap": 0,
          "y_calls": 0, "a_het": 0, "a_homalt": 0}
    autosomes = {str(i) for i in range(1, 23)}
    for c in stats["chroms"]:
        for k in t:
            t[k] += cast(int, c.get(k, 0))
        key = chrom_key(c["chrom"]).upper()
        par = c.get("par") or {"n": 0, "het": 0, "homalt": 0, "hap": 0}
        if key in autosomes:
            cls["A"] += c["n"]
            sx["a_het"] += c["het"]
            sx["a_homalt"] += c["homalt"]
        elif key == "X":
            cls["X"] += c["n"]
            sx["x_rows"] += c["n"]
            sx["x_n"] += c["n"] - par["n"]
            sx["x_het"] += c["het"] - par["het"]
            sx["x_homalt"] += c["homalt"] - par["homalt"]
            sx["x_hap"] += c["hap"] - par["hap"]
        elif key == "Y":
            cls["Y"] += c["n"]
            sx["y_calls"] += c["n"] - par["n"]
        elif key in ("M", "MT"):
            cls["M"] += c["n"]
        else:
            cls["O"] += c["n"]
    tv = t["snv"] - t["ti"]
    counts = VariantCounts(
        total=t["n"], snv=t["snv"], indel_other=t["n"] - t["snv"],
        heterozygous=t["het"], homozygous_alt=t["homalt"], hom_ref_rows=t["homref"],
        other_gt=t["n"] - t["het"] - t["homalt"] - t["homref"], haploid=t["hap"],
        transitions=t["ti"], transversions=tv,
        ti_tv=round(t["ti"] / tv, 3) if tv else None,
        autosomes=cls["A"], chr_x=cls["X"], chr_y=cls["Y"], chr_m=cls["M"],
        other_contigs=cls["O"], no_rsid=t["norsid"], no_rsid_note=no_rsid_note)
    quality = CallQualityStats(
        mean_dp=round(t["dp_sum"] / t["dp_n"], 1) if t["dp_n"] else None,
        mean_gq=round(t["gq_sum"] / t["gq_n"], 1) if t["gq_n"] else None,
        rows_with_dp=t["dp_n"], rows_with_gq=t["gq_n"])
    return counts, sx, quality


def meta_values(conn: sqlite3.Connection) -> dict[str, str | None]:
    """The upload metadata used by the summary."""
    keys = ("subject_name", "subject_sex", "subject_age", "genome_summary_stats",
            "total_variants", "variants_with_rsid")
    values = {r["key"]: r["value"] for r in conn.execute(
        f"SELECT key,value FROM meta WHERE key IN ({','.join('?' * len(keys))})", keys)}
    if not variant_identity.catalog_bundle(conn):
        values.pop("variants_with_rsid", None)
    return values


def upload_count(conn: sqlite3.Connection) -> int | None:
    """Only the decimal count written by the uploader supports cache or WGS decisions."""
    row = conn.execute("SELECT value FROM meta WHERE key='total_variants'").fetchone()
    if row is None or not re.fullmatch(r"[0-9]+", str(row[0])):
        return None
    return int_or_none(row[0])


def row_count_matches(conn: sqlite3.Connection, stored: object) -> bool:
    """Check cache freshness without an unbounded table count (D30).

    The uploader writes the count and inserts sequential IDs in one pass. Check
    the recorded count first, then seek the greatest rowid. A larger ID may mean
    gaps or added rows, so count at most one row beyond the claim. As long as
    uploads remain append-only, the fast path is exact. A manual deletion that
    preserves the greatest rowid and the metadata count would escape detection.
    """
    if type(stored) is not int or stored < 0 or upload_count(conn) != stored:
        return False
    m = conn.execute("SELECT max(rowid) FROM variants").fetchone()[0]
    if m == stored:                 # the dense table every upload produces
        return True
    if m is None:                   # no rows at all
        return stored == 0
    if m < stored:                  # fewer rows than the statistics claim
        return False
    return conn.execute("SELECT count(*) FROM (SELECT 1 FROM variants LIMIT ?)",
                        (stored + 1,)).fetchone()[0] == stored


def _has_counts(value: object, keys: tuple[str, ...]) -> bool:
    return isinstance(value, dict) and all(
        type(value.get(k)) is int and value[k] >= 0 for k in keys)


# These genotypes are counted separately for each pseudoautosomal region (PAR).
_PAR_GENOTYPES = ("het", "homalt", "hap")
_CHROM_COUNTS = ("n", "snv", "ti", *_PAR_GENOTYPES, "homref", "norsid",
                 "dp_sum", "dp_n", "gq_sum", "gq_n")
_FREQUENCY_BANDS = (*frequencies.BANDS, "not_seen", "no_reference")


def _valid_contig(c: object) -> bool:
    if (not isinstance(c, dict) or not isinstance(c.get("chrom"), str)
            or not _has_counts(c, _CHROM_COUNTS)):
        return False
    n = c["n"]
    if (n == 0 or not c["ti"] <= c["snv"] <= n or c["norsid"] > n
            or sum(c[k] for k in (*_PAR_GENOTYPES, "homref")) > n):
        return False
    for total, measured in (("dp_sum", "dp_n"), ("gq_sum", "gq_n")):
        if c[measured] > n or c[total] >= 2**63 or (c[measured] == 0 and c[total] != 0):
            return False

    par = c.get("par")
    if chrom_key(c["chrom"]).upper() not in PAR_GRCH37:
        return "par" in c and par is None
    if not isinstance(par, dict) or not _has_counts(par, ("n", *_PAR_GENOTYPES)):
        return False
    return (par["n"] <= n
            and all(par[k] <= c[k] for k in _PAR_GENOTYPES)
            and sum(par[k] for k in _PAR_GENOTYPES) <= par["n"]
            and sum(c[k] - par[k] for k in _PAR_GENOTYPES) <= n - par["n"])


def _valid_frequency_counts(
    frequency: object, stamp: object, row_count: int, snv_count: int,
) -> bool:
    if stamp is None:
        return frequency is None
    if not isinstance(stamp, str) or not stamp or not isinstance(frequency, dict):
        return False
    for view in ("overall", *frequencies.POPULATIONS):
        groups = frequency.get(view)
        if not isinstance(groups, dict):
            return False
        for group, total in (("snv", snv_count), ("indel_other", row_count - snv_count)):
            bands = groups.get(group)
            if (not isinstance(bands, dict) or not _has_counts(bands, (*_FREQUENCY_BANDS, "ac_zero"))
                    or sum(bands[k] for k in _FREQUENCY_BANDS) != total
                    or bands["ac_zero"] > (bands["very_rare"] if view == "overall" else 0)):
                return False
    return True


def stored_stats(
    conn: sqlite3.Connection, raw: str | bytes | bytearray | None,
) -> VariantStats | None:
    """Return structurally consistent cached statistics for the current builds."""
    if not raw:
        return None
    try:
        st = json.loads(raw)
    except (TypeError, ValueError, RecursionError):
        return None
    if (not isinstance(st, dict) or not _has_counts(st, ("stats_version", "row_count"))
            or st["stats_version"] != STATS_VERSION):
        return None
    chroms = st.get("chroms")
    if not isinstance(chroms, list) or not all(_valid_contig(c) for c in chroms):
        return None
    row_count = st["row_count"]
    if (len({c["chrom"] for c in chroms}) != len(chroms)
            or sum(c["n"] for c in chroms) != row_count
            or not _valid_frequency_counts(st.get("frequency"), st.get("freq_built_at"),
                                           row_count, sum(c["snv"] for c in chroms))
            or not row_count_matches(conn, row_count)):
        return None
    if not variant_identity.catalog_bundle(conn) and any(c["norsid"] != c["n"] for c in chroms):
        return None
    # Frequencies built (or rebuilt) after the stats were stored invalidate the cache.
    r = conn.execute("SELECT value FROM meta WHERE key='variant_freq_built_at'").fetchone()
    current = r[0] if r else None
    if st.get("freq_built_at") != current:
        return None
    return cast(VariantStats, st)


def int_or_none(v: object) -> int | None:
    try:
        return int(str(v).strip())
    except (TypeError, ValueError):
        return None
