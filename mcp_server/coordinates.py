"""Variant identifiers, genome builds and GRCh38 to GRCh37 liftover."""

from __future__ import annotations

import os
import re
from collections.abc import Buffer
from typing import Protocol, SupportsIndex, SupportsInt

from . import config
from .coverage import chrom_key
from .errors import GenoscopeError, NotFound

_RSID = re.compile(r"(?:rs)?(\d+)$", re.IGNORECASE)
_BUILDS = {"grch37": "GRCh37", "hg19": "GRCh37", "b37": "GRCh37", "37": "GRCh37",
           "grch38": "GRCh38", "hg38": "GRCh38", "b38": "GRCh38", "38": "GRCh38"}
_MAX_POSITION = 2**31 - 1  # Same coordinate bound as the trait panel.


class _CoordinateConverter(Protocol):
    def convert_coordinate(
        self, chromosome: str, position: int
    ) -> list[tuple[str, int, str, int]] | None: ...


_LIFTOVER: dict[str, _CoordinateConverter] = {}  # Chain loads cost tens of MB.


def norm_rsid(v: object) -> str | None:
    """Normalize trailing digits as an rsID for internal lookups."""
    if not v:
        return None
    m = _RSID.search(str(v).strip())
    return f"rs{int(m.group(1))}" if m else None


def exact_rsid(value: object) -> str | None:
    """Public IDs and page identities must match the entire value."""
    raw = str(value).strip()
    match = _RSID.fullmatch(raw) if raw.isascii() else None
    if match:
        try:
            return f"rs{int(match.group(1))}"
        except ValueError:  # Python's integer conversion limit
            pass
    return None


def public_rsid(value: str) -> str:
    rsid = exact_rsid(value)
    if rsid is not None:
        return rsid
    raise GenoscopeError(
        f"invalid rsid {value!r}; expected digits with an optional 'rs' prefix",
        suggestion="Use rsid='rs123', query_findings(genoset='gs123') for a rule, "
                   "or query_variant(chrom='1', pos=123) for a coordinate.")


def public_position(value: int | str) -> int:
    """Validate a 1-based position from a tool argument or a resource URI."""
    if isinstance(value, str):
        try:
            pos = int(value)
        except ValueError:
            pos = None
    else:
        pos = value
    if type(pos) is int and 1 <= pos <= _MAX_POSITION:
        return pos
    raise GenoscopeError(f"coordinates must be integers between 1 and {_MAX_POSITION}",
                         entity="coordinate")


def normalize_build(build: object) -> str:
    key = str(build).strip().lower()
    if key not in _BUILDS:
        raise GenoscopeError(f"unknown build {build!r}; use GRCh37 or GRCh38",
                             suggestion="GRCh37 (hg19) is this genome's build")
    return _BUILDS[key]


def lift_to_grch37(
    chrom: object, pos: str | Buffer | SupportsInt | SupportsIndex
) -> tuple[str, int]:
    """Lift a 1-based GRCh38 coordinate to GRCh37 using the configured UCSC chain.

    Preserve the input chromosome's prefix style and raise NotFound if the
    dependency, chain or a unique target is unavailable.
    """
    try:
        from pyliftover import LiftOver  # type: ignore[import-untyped]
    except ImportError:
        raise NotFound("GRCh38->GRCh37 liftover unavailable: pyliftover not installed",
                       entity="liftover", suggestion="pip install pyliftover") from None
    chain = config.liftover_chain_path()
    if not os.path.exists(chain):
        raise NotFound(f"liftover chain not found: {chain}", entity="liftover_chain",
                       suggestion="place ref/hg38ToHg19.over.chain.gz or set $LIFTOVER_CHAIN")
    lo = _LIFTOVER.get(chain) or _LIFTOVER.setdefault(chain, LiftOver(chain))
    has_chr = str(chrom)[:3].lower() == "chr"
    key = chrom_key(chrom)
    source = "chrM" if key == "MT" else f"chr{key}"
    res = lo.convert_coordinate(source, int(pos) - 1)  # pyliftover uses 0-based positions
    if not res:
        raise NotFound(f"{chrom}:{pos} does not lift from GRCh38 to GRCh37",
                       entity="liftover", suggestion="the coordinate may fall in an "
                       "assembly gap or inversion; try querying by rsID instead")
    targets = {(hit[0], hit[1]) for hit in res}
    if len(targets) != 1:
        raise NotFound(f"{chrom}:{pos} maps to multiple GRCh37 locations",
                       entity="liftover", suggestion="query by rsID or specify GRCh37")
    new_chrom, new_pos0 = targets.pop()
    if not has_chr and new_chrom.startswith("chr"):
        new_chrom = new_chrom[3:]
    return new_chrom, new_pos0 + 1
