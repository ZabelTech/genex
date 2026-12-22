"""Experimental, mergeable binary score accumulator for the synthetic BUILD pilot.

The two totals are integer multiples of 2**-2148, the smallest exact product of
two finite binary64 values. The scaled integers grow with the log of the term
count and are rounded only when exporting a score. This implementation has no
production callers.
"""


class BinaryTotals:
    def __init__(self) -> None:
        self.raw = 0
        self.scale = 0

    def add(self, weight: float, dosage: float) -> None:
        w, wd = weight.as_integer_ratio()
        d, dd = dosage.as_integer_ratio()
        term = (w * d) << (2150 - wd.bit_length() - dd.bit_length())
        self.raw += term
        self.scale += abs(term)

    def merge(self, other: "BinaryTotals") -> None:
        self.raw += other.raw
        self.scale += other.scale

    def export(self) -> tuple[float, float]:
        return self.raw / (1 << 2148), self.scale / (1 << 2148)


def _panel_partition(args):
    import math
    import numpy as np
    import build_prs_distributions as builder

    terms, kind, n, sites = args
    totals = [BinaryTotals() for _ in range(n)]
    for term in terms:
        weight = math.log(term.weight) if kind in ("OR", "HR") else term.weight
        # The unit-weight contribution is the native harmonized, imputed dosage.
        doses = builder._accumulate([term._replace(weight=1.)], "beta", np.zeros(n), sites, {})
        for total, dosage in zip(totals, doses, strict=True):
            total.add(weight, float(dosage))
    return totals


def single_model_panel(prs_db, panel_path, workers):
    """Native VCF reader and dosage rules, exact reduction on one synthetic score."""
    from concurrent.futures import ProcessPoolExecutor, as_completed
    import build_prs_distributions as builder

    model, = builder.load_models(prs_db, fill_eaf=True).values()
    terms = model["variants"]
    positions = {(builder.chrom_key(t.chrom), t.pos) for t in terms}
    samples, sites = builder.read_panel(panel_path, positions)
    chunks = [(terms[i::workers], model["weight_type"], len(samples), sites)
              for i in range(workers)]
    combined = [BinaryTotals() for _ in samples]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for future in as_completed([pool.submit(_panel_partition, chunk) for chunk in chunks]):
            for total, part in zip(combined, future.result(), strict=True):
                total.merge(part)
    return [total.export() for total in combined]
