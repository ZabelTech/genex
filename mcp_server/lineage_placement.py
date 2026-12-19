"""Y marker placement shared by the offline reference build and the lineage tool."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Generic, Literal, TypedDict, TypeVar

Y_MIN_DERIVED = 2
Y_MAX_ANCESTRAL = 0
# D15: ancestral markers are tolerated in proportion to a node's own evidence, never as an
# absolute ceiling (a 160-derived-to-4-ancestral node is better supported than a 3-to-0 one).
# `max(Y_MAX_ANCESTRAL, (d + a) // denom)` with the denominators below; measured in
# specs/lineage/spec.md ("Error-rate sweep").
Y_ANCESTRAL_DENOM = 20             # result rule: at most 1 ancestral marker in 20

Key = TypeVar("Key", int, str)
MarkerState = Literal["derived", "ancestral", "no_call"]
Mask = Sequence[Sequence[int]]


class YNode(TypedDict, Generic[Key]):
    name: str
    parent: int
    reportable: bool
    markers: list[Key]


class YWalk(TypedDict):
    counts: list[tuple[int, int, int]]  # derived, ancestral, no call
    walked_path: list[int]
    result: int | None


def in_mask(pos: int, mask: Mask) -> bool:
    lo, hi = 0, len(mask)
    while lo < hi:
        mid = (lo + hi) // 2
        if mask[mid][1] < pos:
            lo = mid + 1
        else:
            hi = mid
    return lo < len(mask) and mask[lo][0] <= pos <= mask[lo][1]


def max_emitted_steps(
    parents: Sequence[int], marker_counts: Sequence[int], reportable: Sequence[bool],
) -> int:
    """Largest number of nodes with markers on any root-to-reportable path."""
    steps, best = [0] * len(parents), 0
    for i, p in enumerate(parents):
        steps[i] = (steps[p] if p >= 0 else 0) + (1 if marker_counts[i] else 0)
        if reportable[i]:
            best = max(best, steps[i])
    return best


def y_allowed_ancestral(d: int, a: int, denom: int = Y_ANCESTRAL_DENOM) -> int:
    """D15: how many ancestral markers a node (or a path) may carry, in proportion to the
    markers that have a state at all. An absolute ceiling of zero rejects exactly the
    best-supported nodes: a node with 160 derived against 4 ancestral is better evidence
    than a three-marker node with 3 against 0, and the result must say so."""
    return max(Y_MAX_ANCESTRAL, (d + a) // denom)


def place_y(nodes: Sequence[YNode[Key]], marker_states: Mapping[Key, MarkerState]) -> YWalk:
    """Walk a Y tree. `nodes`: preorder dicts {name, parent, reportable, markers: [keys]};
    `marker_states`: key -> 'derived' | 'ancestral' | 'no_call' (missing keys are no_call).
    A child is a candidate when d >= 1 and d > a; a child with d == a == 0 is transparent
    and replaced by its own children (it joins the walked path when passed through); any
    other child is a dead end. Descend into the candidate with the largest d - a, then the
    larger d, then the name. The result is the deepest reportable node on the walked path
    with d >= Y_MIN_DERIVED and a <= y_allowed_ancestral(d, a) (D15: proportional to the
    node's own evidence, not an absolute ceiling of zero).
    -> {"counts": [(d, a, n)], "walked_path": [idx], "result": idx | None}."""
    counts = []
    children: list[list[int]] = [[] for _ in nodes]
    for i, nd in enumerate(nodes):
        d = a = n = 0
        for k in nd["markers"]:
            s = marker_states.get(k, "no_call")
            if s == "derived":
                d += 1
            elif s == "ancestral":
                a += 1
            else:
                n += 1
        counts.append((d, a, n))
        if nd["parent"] >= 0:
            children[nd["parent"]].append(i)

    def gather(i: int, via: list[int], out: list[tuple[int, list[int]]]) -> None:
        for c in children[i]:
            d, a, _ = counts[c]
            if d >= 1 and d > a:
                out.append((c, via))
            elif d == 0 and a == 0:
                gather(c, via + [c], out)

    path, cur = [0], 0
    while True:
        cands: list[tuple[int, list[int]]] = []
        gather(cur, [], cands)
        if not cands:
            break
        best = min(cands, key=lambda x: (-(counts[x[0]][0] - counts[x[0]][1]),
                                         -counts[x[0]][0], nodes[x[0]]["name"]))
        path.extend(best[1])
        path.append(best[0])
        cur = best[0]
    result = None
    for i in reversed(path):
        d, a, _ = counts[i]
        if nodes[i]["reportable"] and d >= Y_MIN_DERIVED and a <= y_allowed_ancestral(d, a):
            result = i
            break
    return {"counts": counts, "walked_path": path, "result": result}
