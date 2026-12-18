"""Flag low-confidence calls and compare repeat observations from the same sample."""

from collections.abc import Iterable, Sequence
from typing import Literal, Protocol, TypeVar, cast, overload


DP_MIN = 10
GQ_MIN = 20

_CountField = Literal["dp", "gq"]
_COUNT_FIELDS: tuple[_CountField, _CountField] = ("dp", "gq")
_Count = TypeVar("_Count", covariant=True)


class _QualityRow(Protocol[_Count]):
    @overload
    def __getitem__(self, key: _CountField, /) -> _Count: ...

    @overload
    def __getitem__(self, key: str, /) -> object: ...


_Row = TypeVar("_Row", bound=_QualityRow[object])


def _quality(row: _QualityRow[object]) -> tuple[int, int, str] | None:
    # Each count's type is checked before its numerical value is used.
    row = cast(_QualityRow[int], row)
    if any(type(row[k]) is not int or row[k] < 0 for k in _COUNT_FIELDS):
        return None
    filt = row["filter"]
    if not isinstance(filt, str) or filt.strip() in ("", ".", "0"):
        return None
    return row["dp"], row["gq"], filt


def independent_references(
    placeholders: Iterable[_Row], calls: Iterable[_QualityRow[object]],
) -> list[_Row]:
    """Splitting a gVCF record copies DP, GQ and FILTER to its 0/0 placeholder.
    Treat exact matches as split siblings. Missing values cannot establish a match.
    """
    qualities = {_quality(row) for row in calls}
    qualities.discard(None)
    return [row for row in placeholders if _quality(row) not in qualities]


def clear_winner(rows: Sequence[_QualityRow[object]]) -> int | None:
    """Index of the unique PASS row at both quality maxima, or None.

    Compare complete observations only. Depth cannot compensate for worse
    genotype quality, and neither metric can override a failed filter.
    """
    if not rows or any(_quality(row) is None for row in rows):
        return None
    rows = cast(Sequence[_QualityRow[int]], rows)
    max_dp = max(row["dp"] for row in rows)
    max_gq = max(row["gq"] for row in rows)
    winners = [i for i, row in enumerate(rows)
               if row["filter"] == "PASS" and row["dp"] == max_dp and row["gq"] == max_gq]
    return winners[0] if len(winners) == 1 else None


def low_confidence(dp: object, gq: object, filt: object) -> bool:
    """Missing counts are unknown. Malformed counts cannot establish quality."""
    return (filt not in (None, "PASS")
            or (dp is not None and (type(dp) is not int or dp < DP_MIN))
            or (gq is not None and (type(gq) is not int or gq < GQ_MIN)))
