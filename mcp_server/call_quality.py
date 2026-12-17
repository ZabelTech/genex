"""Compare repeat observations of one allele from the same sample."""


def _quality(row):
    if any(type(row[k]) is not int or row[k] < 0 for k in ("dp", "gq")):
        return None
    filt = row["filter"]
    if not isinstance(filt, str) or filt.strip() in ("", ".", "0"):
        return None
    return row["dp"], row["gq"], filt


def independent_references(placeholders, calls):
    """Splitting a gVCF record copies DP, GQ and FILTER to its 0/0 placeholder.
    Treat exact matches as split siblings. Missing values cannot establish a match.
    """
    qualities = {_quality(row) for row in calls}
    qualities.discard(None)
    return [row for row in placeholders if _quality(row) not in qualities]


def clear_winner(rows) -> int | None:
    """Index of the unique PASS row at both quality maxima, or None.

    Compare complete observations only. Depth cannot compensate for worse
    genotype quality, and neither metric can override a failed filter.
    """
    if not rows or any(_quality(row) is None for row in rows):
        return None
    max_dp = max(row["dp"] for row in rows)
    max_gq = max(row["gq"] for row in rows)
    winners = [i for i, row in enumerate(rows)
               if row["filter"] == "PASS" and row["dp"] == max_dp and row["gq"] == max_gq]
    return winners[0] if len(winners) == 1 else None
