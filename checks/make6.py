"""Construct a 32-fibre, 19-direction certificate for k=6 (Python 3.10+)."""

import json
from itertools import combinations, permutations
from pathlib import Path
from random import Random

if not __debug__:
    raise RuntimeError("Do not disable assertions")

Q = 32
pairs = list(combinations(range(6), 2))


def masks():
    # An exhaustive and very small independent atlas.
    unseen = set()
    for code in range(1 << 15):
        deg = [0] * 6
        for j, (u, v) in enumerate(pairs):
            if code >> j & 1:
                deg[u] += 1
                deg[v] += 1
        if min(deg) >= 3:
            unseen.add(code)
    out = []
    while unseen:
        x = min(unseen)
        e = [p for j, p in enumerate(pairs) if (x >> j) & 1]
        out.append(e)
        for perm in permutations(range(6)):
            unseen.discard(
                sum(1 << pairs.index(tuple(sorted((perm[u], perm[v])))) for u, v in e)
            )
    assert len(out) == 19
    return sorted(out, key=len, reverse=True)


def choose(rnd, free, size):
    # A circuit of the specified length, all labels still free.
    if len(free) < size:
        return
    for _ in range(160):
        a = rnd.sample(sorted(free), size - 1)
        span = {0}
        for x in a:
            span.update([v ^ x for v in span])
        if len(span) < 2 ** (size - 1):
            continue
        y = 0
        for x in a:
            y ^= x
        if y in free:
            return a + [y]


def make(rnd, atlas):
    rows = [{x: 0} for x in range(Q)]
    blocks = []
    for E in atlas:
        for trial in range(4000):
            order = rnd.sample(range(Q), 6)
            edges = [sorted((order[u], order[v])) for u, v in E]
            if any(v in rows[u] for u, v in edges):
                continue
            updates = []
            for x in order:
                to = [a + b - x for a, b in edges if x in (a, b)]
                labels = choose(rnd, set(range(1, Q)) - set(rows[x].values()), len(to))
                if not labels:
                    break
                updates.append((x, dict(zip(to, labels))))
            if len(updates) == 6:
                blocks.append((order, edges))
                for x, new in updates:
                    rows[x].update(new)
                break
        else:
            return
    for row in rows:
        free = sorted(set(range(Q)) - set(row.values()))
        rnd.shuffle(free)
        for t in range(Q):
            if t not in row:
                row[t] = free.pop()
    return [[r[t] for t in range(Q)] for r in rows], blocks


def all_supports(rows):
    # For each set of at most six fibres list all zero-sum supports
    # using every element. The first row alone rejects most candidates.
    res = []
    for k in range(4, 7):
        for V in combinations(range(len(rows)), k):
            allowed = []
            for i, x in enumerate(V):
                r = rows[x]
                J = [j for j in range(k) if i != j]
                nbr = []
                a, b, c = (r[V[j]] for j in J[:3])
                if k == 4:
                    ok = a ^ b ^ c == 0
                elif k == 5:
                    d = r[V[J[3]]]
                    ok = a ^ b ^ c ^ d in (0, a, b, c, d)
                else:
                    d, e = r[V[J[3]]], r[V[J[4]]]
                    w = a ^ b ^ c ^ d ^ e
                    ok = w in (
                        0,
                        a,
                        b,
                        c,
                        d,
                        e,
                        a ^ b,
                        a ^ c,
                        a ^ d,
                        a ^ e,
                        b ^ c,
                        b ^ d,
                        b ^ e,
                        c ^ d,
                        c ^ e,
                        d ^ e,
                    )
                if not ok:
                    break
                for l in range(3, k):
                    for z in combinations(J, l):
                        t = 0
                        for j in z:
                            t ^= r[V[j]]
                        if t == 0:
                            nbr.append(sum(1 << j for j in z))
                allowed.append(nbr)
            else:
                cand = [()]
                for i, ch in enumerate(allowed):
                    cand = [
                        s + (p,)
                        for s in cand
                        for p in ch
                        if all((p >> j & 1) == (q >> i & 1) for j, q in enumerate(s))
                    ]
                for s in cand:
                    res.append(
                        frozenset(
                            (V[u], V[v])
                            for u, v in combinations(range(k), 2)
                            if s[u] >> v & 1
                        )
                    )
    return res


def generate():
    atlas = masks()
    rnd = Random(174849)
    for attempt in range(150):
        results = make(rnd, atlas)
        if results is None:
            continue
        rows, blocks = results
        supports = all_supports(rows)
        anchor = []
        for verts, E in blocks:
            assert frozenset(map(tuple, E)) in supports
            good = [e for e in E if sum(tuple(e) in t for t in supports) == 1]
            if not good:
                break
            anchor.append(good[0])
        print(
            "attempt",
            attempt,
            "total zero-sum supports",
            len(supports),
            "unique anchors",
            len(anchor),
            flush=True,
        )
        if len(anchor) == len(atlas):
            data = {
                "q": Q,
                "rows": rows,
                "vertices": [v for v, e in blocks],
                "anchors": anchor,
            }
            with Path("candidate.json").open("x", encoding="utf-8") as out:
                out.write(json.dumps(data, indent=1))
            return
    raise RuntimeError("no certificate in search budget")


if __name__ == "__main__":
    generate()
