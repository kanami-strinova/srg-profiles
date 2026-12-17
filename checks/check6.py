"""Independent certificate verifier. Python 3.10+ standard library only.

For every 6-set, a binary column per possible edge has its two row labels
in disjoint bit positions. Every zero-sum support on at most 6 vertices
extends by isolated vertices to one of these kernels.
"""

import json
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError("Do not disable assertions")


def key(E):
    v = sorted({x for uv in E for x in uv})
    assert len(v) == 6 and all(sum(x in edge for edge in E) >= 3 for x in v)
    # A minimum-degree-three 6-graph is connected. Its complement consists
    # of paths and cycles. These component signatures are a complete test.
    rest = set(v)
    parts = []
    while rest:
        q = [rest.pop()]
        vertices = 0
        lengths = []
        for x in q:
            vertices += 1
            N = [y for y in v if x != y and (min(x, y), max(x, y)) not in E]
            lengths.append(len(N))
            for y in N:
                if y in rest:
                    rest.remove(y)
                    q.append(y)
        parts.append(("C" if min(lengths) == 2 else "P") + str(vertices))
    return "+".join(sorted(parts))


def read():
    obj = json.loads(Path(__file__).with_name("grid6.json").read_text(encoding="utf-8"))
    q = obj["q"]
    rows = obj["rows"]
    assert q == 32 and len(rows) == q
    assert all(sorted(r) == list(range(q)) and r[i] == 0 for i, r in enumerate(rows))
    anchors = list(map(tuple, obj["anchors"]))
    assert len(anchors) == len(set(anchors)) == 19
    assert all(0 <= x < y < q for x, y in anchors)
    return rows, anchors


def verify():
    rows, anchors = read()
    q = len(rows)
    pairs = list(combinations(range(6), 2))
    lhs = [(i, j, 5 * i, 5 * j) for i, j in pairs]
    result = set()
    dist = Counter()
    for subset in combinations(range(q), 6):
        base = {}
        ker = [0]
        for idx, (i, j, r, s) in enumerate(lhs):
            x, y = subset[i], subset[j]
            col = (rows[x][y] << r) | (rows[y][x] << s)
            uses = 1 << idx
            while col:
                p = col.bit_length()
                if p not in base:
                    base[p] = col, uses
                    break
                a, b = base[p]
                col ^= a
                uses ^= b
            else:
                ker += [w ^ uses for w in ker]
        dist[len(ker)] += 1
        for w in ker[1:]:
            E = frozenset(
                (subset[i], subset[j]) for t, (i, j) in enumerate(pairs) if w >> t & 1
            )
            result.add(E)
    assert sum(dist.values()) == comb(q, 6)
    print(
        "All six-subsets",
        sum(dist.values()),
        "kernel size histogram",
        sorted(dist.items()),
    )
    print("All nonempty supports with at most six vertices", len(result))
    print(
        "By number of vertices",
        sorted(Counter(len(set().union(*E)) for E in result).items()),
    )
    assert dist == {1: 906172, 2: 20} and len(result) == 20
    assert all(len(set().union(*E)) == 6 for E in result)
    types = []
    for e in anchors:
        hits = [E for E in result if e in E]
        assert len(hits) == 1
        assert set(anchors).intersection(hits[0]) == {e}
        typ = key(hits[0])
        types.append(typ)
        print("Anchor", len(types) - 1, e, "complement", typ)
    assert len(set(types)) == 19
    assert types[0] == "+".join(["P1"] * 6)
    assert types[7] == "P2+P2+P2" and anchors[7] == (7, 12)
    others = [sorted(E) for E in result if not E.intersection(anchors)]
    assert len(others) == 1
    print("Independent directions: 19; distinct six-profiles:", 2 ** len(types))
    print(
        "SRG parameters",
        q * q,
        (q * q - q) // 2,
        (q * q - 2 * q) // 4,
        (q * q - 2 * q) // 4,
    )


def adjacent(i, j, mask=0):
    """Vertices 0..1023, bit r of mask toggles anchor r, in JSON order."""
    if not hasattr(adjacent, "parameters"):
        adjacent.parameters = read()
    rows, anchors = adjacent.parameters
    a, u = divmod(i, 32)
    b, v = divmod(j, 32)
    sig = sum(
        (mask >> r) & 1 for r, e in enumerate(anchors) if e == (min(a, b), max(a, b))
    )
    return (sig + (u & rows[a][b]).bit_count() + (v & rows[b][a]).bit_count()) & 1


if __name__ == "__main__":
    verify()
