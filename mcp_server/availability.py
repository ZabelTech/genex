"""Best-effort checks for optional follow-up calls."""

import logging
from collections.abc import Callable
from contextlib import closing
from typing import TypeVar

from . import config
from .errors import GenoscopeError
from .sqlite_checks import has_table

_log = logging.getLogger("genoscope.tools")
_T = TypeVar("_T")


def hint(label: str, fn: Callable[[], _T]) -> _T | None:
    """Run a `next` prerequisite check. Never raises (D9): the hint is optional and the
    tool's own data was already read. A GenoscopeError means the source is simply absent
    (silent); anything else (e.g. 'database is locked') is logged and the hint omitted."""
    try:
        return fn()
    except GenoscopeError:
        return None
    except Exception:  # noqa: BLE001 — optional hint must never fail the tool
        _log.warning("next hint %r suppressed", label, exc_info=True)
        return None


def has_genotype_attrs(rsid: str | None = None) -> bool:
    """snpedia.db has `genotype_attrs` (and, given `rsid`, a row for it)."""
    def check() -> bool:
        with closing(config.connect_ro("snpedia")) as sn:
            if not has_table(sn, "genotype_attrs"):
                return False
            if rsid is None:
                return True
            return sn.execute("SELECT 1 FROM genotype_attrs WHERE rsid=? LIMIT 1",
                              (rsid,)).fetchone() is not None
    return bool(hint("genotype_attrs", check))


def has_pop_freq() -> bool:
    def check() -> bool:
        with closing(config.connect_ro("snpedia")) as sn:
            return has_table(sn, "pop_freq")
    return bool(hint("pop_freq", check))
