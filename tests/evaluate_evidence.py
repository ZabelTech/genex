"""Offline synthetic controls only. See specs/plans/evidence-evaluation.md."""

import argparse
import hashlib
import json
from collections import Counter
from dataclasses import dataclass
from itertools import product
from types import MappingProxyType


@dataclass(frozen=True)
class Source:
    release: str
    ancestors: tuple[str, ...]
    data: bytes
    license: str = "project-authored test material"
    redistribution: str = "no separate redistribution grant"
    scope: str = "synthetic software check only"


# Model three streams for fault injection. The authorship is shared and the
# identifiers fictional. These are never admissible as independent evidence.
SOURCES = MappingProxyType({
    "input": Source("calls-v1", ("mock-instrument",), b"""\
AFR dense chr1:7:A:G 0/1 callable
AFR sparse chr1:7:A:G 0/1 gap
EUR dense chr1:7:A:G 0/1 callable
EUR sparse chr1:7:A:G 0/1 gap
"""),
    "catalog": Source("lookup-v1", ("mock-registry",), b"""\
{"1:7:A:G": {"id": "marker7", "assertions": ["positive", "negative"]},
 "P": [12,22,31,34,41], "Q": [1,4,8,11,18]}
"""),
    # Hand worksheet, columns are endpoint, case, dense answer, sparse answer.
    "truth": Source("worksheet-v1", ("mock-review",), b"""\
normalization snp 1:7:A:G:0/1 1:7:A:G:0/1
identity snp marker7 marker7
interpretation direct measured measured
interpretation gap supplied_reference abstain:unread
interpretation discordance abstain:discordant abstain:discordant
promotion P+ abstain:unstable:100 abstain:unstable:100
promotion P- abstain:unstable:0 abstain:unstable:0
promotion Q+ 100:upper 100:upper
promotion Q- 0:lower 0:lower
promotion observed 50:central 50:central
promotion supplied 100:upper 100:upper
"""),
})

DIGESTS = {
    "input": "b4ce83379840549b076ce322025a9a0a164148ad6f51e70a9138b0f6a9c38d14",
    "catalog": "22af0d5d8579c32854614683c6b42adc0740f3c249a051b4129226e77bdd5130",
    "truth": "e1aa949286ddf5a23d856be9b9451a3375911233151e1f95c848ee549ac93ca0",
}
POPULATIONS = ("AFR", "EUR")
ASSAYS = ("dense", "sparse")
ENDPOINTS = ("normalization", "identity", "interpretation", "promotion")


def verify(sources):
    """Check all declared ancestry and exact bytes before opening the worksheet."""
    if sources.keys() != DIGESTS.keys():
        raise ValueError("missing or unexpected source roles")
    seen, digests = set(), {}
    for role, src in sources.items():
        if not isinstance(src, Source) or not src.ancestors:
            raise ValueError(f"{role}: missing provenance")
        fields = (src.release, src.license, src.redistribution, src.scope, *src.ancestors)
        if not all(isinstance(s, str) and s.strip() for s in fields):
            raise ValueError(f"{role}: incomplete provenance")
        lineage = {s.strip().casefold() for s in (src.release, *src.ancestors)}
        digest = hashlib.sha256(src.data).hexdigest()
        if seen & lineage or digest in digests.values():
            raise ValueError(f"{role}: reused source or bytes")
        seen.update(lineage)
        digests[role] = digest
    if digests != DIGESTS:
        raise ValueError("source digest mismatch")
    if sources != SOURCES:
        raise ValueError("unapproved provenance change")


def ranks(panel, sign):
    """Exact RULES example only. Integer gaps exceed the tie tolerance."""
    def rank(x):
        # Both five-value panels have distinct extrema, with no endpoint tie.
        lower = sum(sign * v < x for v in panel)
        upper = sum(sign * v <= x for v in panel)
        return 50 * (lower + upper) // len(panel)

    return tuple(rank(sign * (19 + 12 * copies)) for copies in (0, 1, 2))


def decision(completions, evidence):
    # Observed heterozygote fixes one copy, supplied reference fixes two.
    # An assumption keeps two only for inspection.
    classes = ["lower" if r <= 5 else "upper" if r >= 95 else "central"
               for r in completions]
    if evidence == "assumed" and len(set(classes)) > 1:
        return f"abstain:unstable:{completions[2]}"
    i = {"observed": 1, "supplied": 2, "assumed": 2}[evidence]
    return f"{completions[i]}:{classes[i]}"


def predictions(calls, catalog):
    """Small test double for the comparison harness, never the deployed caller."""
    lookup = json.loads(catalog)
    results = {}
    for line in calls.decode().splitlines():
        population, assay, raw, gt, track = line.split()
        group = population, assay
        locus = raw.removeprefix("chr")
        record = lookup[locus]
        results[*group, "normalization", "snp"] = f"{locus}:{gt}"
        results[*group, "identity", "snp"] = record["id"]
        results[*group, "interpretation", "direct"] = (
            "measured" if gt == "0/1" else "abstain:unread")
        results[*group, "interpretation", "gap"] = (
            "supplied_reference" if track == "callable" else "abstain:unread")
        assertions = record["assertions"]
        results[*group, "interpretation", "discordance"] = (
            "abstain:discordant" if len(set(assertions)) > 1 else assertions[0])
        for panel, sign in product(("P", "Q"), (1, -1)):
            case = panel + ("+" if sign == 1 else "-")
            results[*group, "promotion", case] = decision(ranks(lookup[panel], sign), "assumed")
        for evidence in ("observed", "supplied"):
            results[*group, "promotion", evidence] = decision(ranks(lookup["P"], 1), evidence)
    return results


def labels(worksheet):
    expected = {}
    for row in worksheet.decode().splitlines():
        endpoint, case, dense, sparse = row.split()
        for pop in POPULATIONS:
            expected[pop, "dense", endpoint, case] = dense
            expected[pop, "sparse", endpoint, case] = sparse
    return expected


def compare(expected, actual):
    groups = list(product(POPULATIONS, ASSAYS, ENDPOINTS))
    if actual.keys() != expected.keys() or any(k[:3] not in groups for k in expected):
        raise ValueError("prediction roster mismatch")
    cells = {}
    for group in groups:
        keys = [k for k in expected if k[:3] == group]
        name = "/".join(group)
        if not keys:
            raise ValueError(f"empty stratum {name}")
        answers = [k for k in keys if not actual[k].startswith("abstain:")]
        reasons = Counter(actual[k].split(":")[1] for k in keys if k not in answers)
        cells[name] = {
            "claim": "HOLD",
            "eligible": len(keys),
            "answered": len(answers),
            "correct": sum(actual[k] == expected[k] for k in answers),
            "abstentions": dict(reasons),
            "disagreements": [k[-1] for k in keys if actual[k] != expected[k]],
        }
    failures = {name: cell for name, cell in cells.items() if cell["disagreements"]}
    if failures:
        raise ValueError(f"synthetic mismatches {failures}")
    return {"validation": "BLOCKED", "synthetic": cells}


def evaluate(sources):
    verify(sources)
    actual = predictions(sources["input"].data, sources["catalog"].data)
    return compare(labels(sources["truth"].data), actual)


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(evaluate(SOURCES), indent=2))
