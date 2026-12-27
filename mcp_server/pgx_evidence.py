"""Defining-site evidence shared by the PGx response and both discovery decks."""

from typing import Literal

from pydantic import BaseModel, StrictInt


class SiteCounts(BaseModel):
    """Measured means a resolved genotype row. Inferred references have separate counts.

    Supplied explicit, depth-derived and historically ambiguous origins partition
    sites_supplied_reference. Estimated is a subset of assumed. Filtered masks
    and not-covered sites are disjoint subsets of undetermined.
    """
    sites_total: StrictInt = 0
    sites_measured: StrictInt = 0
    sites_supplied_reference: StrictInt
    sites_supplied_explicit: StrictInt = 0
    sites_supplied_depth: StrictInt = 0
    sites_supplied_unknown: StrictInt = 0
    sites_assumed: StrictInt = 0
    sites_estimated: StrictInt = 0
    sites_undetermined: StrictInt = 0
    sites_filtered: StrictInt = 0
    sites_not_covered: StrictInt = 0

    def discovery_support(self) -> Literal["direct", "inferred"] | None:
        """D23(b). Missing or inconsistent evidence cannot support a card."""
        if any(type(n) is not int or n < 0
               for n in (self.sites_total, self.sites_measured, self.sites_supplied_reference,
                         self.sites_supplied_explicit, self.sites_supplied_depth,
                         self.sites_supplied_unknown, self.sites_assumed, self.sites_estimated,
                         self.sites_undetermined, self.sites_filtered, self.sites_not_covered)):
            return None
        supplied = self.sites_supplied_explicit + self.sites_supplied_depth + self.sites_supplied_unknown
        resolved = self.sites_measured + self.sites_supplied_reference + self.sites_assumed
        if (not resolved or resolved + self.sites_undetermined != self.sites_total
                or supplied != self.sites_supplied_reference
                or self.sites_estimated > self.sites_assumed
                or self.sites_not_covered + self.sites_filtered > self.sites_undetermined):
            return None
        return "direct" if self.sites_measured else "inferred"

    def supplied_note(self) -> str | None:
        if not self.sites_supplied_reference:
            return None
        return (f"Direct genotype calls: {self.sites_measured}. "
                f"References inferred from supplied coverage: {self.sites_supplied_reference} "
                f"({self.sites_supplied_explicit} explicit status, "
                f"{self.sites_supplied_depth} depth-derived, "
                f"{self.sites_supplied_unknown} unknown origin). "
                "Regional coverage cannot confirm a site genotype.")
