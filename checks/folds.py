"""Enumerate all folds through order six and verify a 256-vertex example.

Run with Python 3.10+ and assertions enabled. Only the standard library is used.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from math import factorial

if not __debug__:
    raise SystemExit("This checker requires assertions. Run without -O or -OO.")


def relabel(edges, perm):
    return frozenset(tuple(sorted((perm[i], perm[j]))) for i, j in edges)


def graph_classes(n):
    """Exhaust all labelled graphs, dropping orbits already examined."""
    pairs = list(combinations(range(n), 2))
    seen = set()
    for mask in range(1 << len(pairs)):
        edges = frozenset(e for i, e in enumerate(pairs) if mask & (1 << i))
        if edges in seen:
            continue
        if any(sum(v in e for e in edges) < 3 for v in range(n)):
            continue
        # At most six vertices and minimum degree three force connectivity.
        orbit = {relabel(edges, p) for p in permutations(range(n))}
        seen.update(orbit)
        yield edges, factorial(n) // len(orbit)


def partitions(n, f=(0,)):
    """Each set partition once, with blocks numbered by first appearance."""
    if len(f) == n:
        yield f
        return
    for b in range(max(f) + 2):
        yield from partitions(n, f + (b,))


def folds(n, edges):
    """Return map counts for one fixed labelled support and one fixed extra row."""
    out = Counter()
    for f in partitions(n):
        p = max(f) + 1
        # The entry in each original vertex equation is a formal binary
        # coefficient vector. The diagonal vanishes before any row additions.
        rows = [0] * n
        for i, j in edges:
            if f[i] != f[j]:
                rows[i] ^= 1 << f[j]
                rows[j] ^= 1 << f[i]
        support = [0] * p
        for x, row in zip(f, rows):
            support[x] ^= row
        if not any(support):
            continue  # constant sign
        if any(r.bit_count() in (1, 2) for r in rows + support):
            continue  # impossible for distinct nonzero labels
        unused = [x for x, r in enumerate(support) if not r]
        if not unused:
            # Through order six, the aggregate support equations already
            # imply every individual equation in this case, without exceptions.
            assert all(r in (0, support[x]) for x, r in zip(f, rows))
            continue

        # Inspect every surviving partition with a fibre outside the support.
        # No assumption about twin vertices or a list of possible folds.
        assert (n, p, len(unused)) == (6, 5, 1)
        y = unused[0]
        for x, r in enumerate(support):
            if x != y:
                assert r == ((1 << p) - 1) ^ (1 << y) ^ (1 << x)
        assert all(x == y or r in (0, support[x]) for x, r in zip(f, rows))
        extra = {r for x, r in zip(f, rows) if x == y and r}
        assert len(extra) == 1
        row = extra.pop()
        size = row.bit_count()
        assert size in (3, 4)
        # Count maps to K4 on 0..3 with external fibre 4, separately for
        # every possible neighbour subset. The entries should be symmetric.
        for perm in permutations(range(p)):
            if perm[y] == 4:
                target = sum(1 << perm[x] for x in range(p) if row & (1 << x))
                out[target] += 1
    for r in (3, 4):
        assert len({out[s] for s in range(16) if s.bit_count() == r}) == 1
    return {r: out[(1 << r) - 1] for r in (3, 4) if out[(1 << r) - 1]}


def enumerate_folds(classes):
    names = {
        "K6-K3": ((3, 4), (3, 5), (4, 5)),
        "K6-P3": ((3, 4), (4, 5)),
        "K6-e": ((4, 5),),
        "K6": (),
    }
    complete = frozenset(combinations(range(6), 2))
    lookup = {
        relabel(complete.difference(missing), p): name
        for name, missing in names.items()
        for p in permutations(range(6))
    }
    found = {}
    for n, graphs in classes.items():
        for edges, aut in graphs:
            for r, count in folds(n, edges).items():
                key = (lookup[edges], r)
                assert key not in found
                found[key] = (count, aut)
    assert found == {
        ("K6-K3", 3): (18, 36),
        ("K6-P3", 3): (6, 12),
        ("K6-e", 4): (24, 48),
        ("K6", 4): (360, 720),
    }
    for (name, r), (count, aut) in sorted(found.items()):
        print(f"{name:5s}  r={r}  maps/Aut = {count}/{aut} = {Fraction(count, aut)}")
    return lookup


# Rows and columns are indexed from 0. Hexadecimal digits encode F_2^4.
PI = [
    tuple(int(c, 16) for c in row)
    for row in [
        "01ab2cef645d7398",
        "e0971adc5264fb83",
        "c30fd68e9b45721a",
        "67105d3cb9f8ea42",
        "f15b0ce24d9a6873",
        "4f1db02983ea576c",
        "f6d24501c93b8a7e",
        "7d1259c063f8b4ae",
        "849c35670aedb1f2",
        "54fc1b728039ead6",
        "1c3b245a760f98ed",
        "c3fd9e6587a041b2",
        "3629ead5b81c0f47",
        "cdba2e5f19786043",
        "731a9482fe5db60c",
        "f79cb2d56314ea80",
    ]
]
Q = 16
PLUS = (0, 1)  # negative only in the second graph
MINUS = (4, 5)  # negative only in the first graph


def changed_supports():
    """Find every sign-changing zero-sum edge set on at most six fibres."""
    pairs = list(combinations(range(Q), 2))
    columns = {
        (x, y): ((PI[x][y] << (4 * x)) | (PI[y][x] << (4 * y)), 1 << i)
        for i, (x, y) in enumerate(pairs)
    }
    changed = set()
    for six in combinations(range(Q), 6):
        pivots = {}
        kernel = [0]
        for e in combinations(six, 2):
            col, mask = columns[e]
            while col and col.bit_length() in pivots:
                a, b = pivots[col.bit_length()]
                col ^= a
                mask ^= b
            if col:
                pivots[col.bit_length()] = (col, mask)
            else:
                kernel += [m ^ mask for m in kernel]
        for m in kernel:
            if bool(m & columns[PLUS][1]) != bool(m & columns[MINUS][1]):
                changed.add(frozenset(e for e in pairs if m & columns[e][1]))
    return changed


def direct_sum(n, edges):
    """Compute Delta T/(2 q^n) directly, without partition or support formulas."""
    adj = [[j for j in range(n) if tuple(sorted((i, j))) in edges] for i in range(n)]
    first = min(range(n), key=lambda i: len(adj[i]))
    order = [first] + adj[first]
    order += [i for i in range(n) if i not in order]
    checks = [[] for _ in order]
    for i in order:
        checks[max(order.index(j) for j in [i] + adj[i])].append(i)
    f = [0] * n

    def visit(depth):
        if depth == n:
            # Both sign tables are positive except for one edge each.
            pos = neg = 0
            for i, j in edges:
                edge = tuple(sorted((f[i], f[j])))
                pos ^= edge == PLUS
                neg ^= edge == MINUS
            return pos - neg
        choices = range(Q)
        if depth == len(adj[first]):
            # The first row uniquely determines its last neighbour.
            row = PI[f[first]]
            total = 0
            for j in adj[first][:-1]:
                total ^= row[f[j]]
            choices = (row.index(total),)
        subtotal = 0
        for x in choices:
            f[order[depth]] = x
            for i in checks[depth]:
                total = 0
                for j in adj[i]:
                    total ^= PI[f[i]][f[j]]
                if total:
                    break
            else:
                subtotal += visit(depth + 1)
        return subtotal

    return visit(0)


def main():
    classes = {n: list(graph_classes(n)) for n in (4, 5, 6)}
    assert [len(gs) for gs in classes.values()] == [1, 3, 19]
    lookup = enumerate_folds(classes)
    assert len(PI) == Q and all(
        row[i] == 0 and sorted(row) == list(range(Q)) for i, row in enumerate(PI)
    )
    blocks = [range(4), range(4, 8)]
    assert changed_supports() == {frozenset(combinations(u, 2)) for u in blocks}
    extras = [
        sum(
            (PI[y][i] ^ PI[y][j] ^ PI[y][k]) == 0
            for i, j, k in combinations(u, 3)
            for y in range(Q)
            if y not in u
        )
        for u in blocks
    ]
    assert extras == [3, 4]
    for n in (4, 5):
        assert all(direct_sum(n, edges) == 0 for edges, _ in classes[n])
    extra4 = [
        sum(
            (PI[y][i] ^ PI[y][j] ^ PI[y][k] ^ PI[y][h]) == 0
            for i, j, k, h in combinations(u, 4)
            for y in range(Q)
            if y not in u
        )
        for u in blocks
    ]
    assert extra4 == [2, 0]
    expected = {
        name: Fraction(a - b, 2)
        for name, (a, b) in [
            ("K6-K3", extras),
            ("K6-P3", extras),
            ("K6-e", extra4),
            ("K6", extra4),
        ]
    }
    observed = {}
    for edges, aut in classes[6]:
        value = Fraction(direct_sum(6, edges), aut)
        if value:
            observed[lookup[edges]] = value
    assert observed == expected
    print("q=16, two changed K4, L3 =", extras, "L4 =", extra4)
    print("All 23 coordinates checked directly. Nonzero at order six", observed)


if __name__ == "__main__":
    main()
