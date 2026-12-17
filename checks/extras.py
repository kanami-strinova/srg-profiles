"""Independent finite checks: Burnside counts and cycle-square formula."""

from collections import Counter, defaultdict
from itertools import combinations
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Do not disable assertions")


def partitions(n, m=1):
    if n == 0:
        yield ()
    for a in range(m, n + 1):
        for p in partitions(n - a, a):
            yield (a,) + p


def fixed(cycles):
    # A permutation fixes only unions of pair orbits. Track degrees capped at 3.
    n = sum(cycles)
    p = []
    for l in cycles:
        a = len(p)
        p.extend(list(range(a + 1, a + l)) + [a])
    remaining = set(combinations(range(n), 2))
    dp = {(0,) * n: 1}
    while remaining:
        u, v = min(remaining)
        deg = [0] * n
        while (u, v) in remaining:
            remaining.remove((u, v))
            deg[u] += 1
            deg[v] += 1
            u, v = sorted((p[u], p[v]))
        nxt = defaultdict(int, dp)
        for t, count in dp.items():
            nxt[tuple(min(3, a + b) for a, b in zip(t, deg))] += count
        dp = nxt
    return dp.get((3,) * n, 0)


def sizes():
    for n in range(4, 9):
        total = 0
        for p in partitions(n):
            div = prod(l**m * factorial(m) for l, m in Counter(p).items())
            total += factorial(n) // div * fixed(p)
        assert total % factorial(n) == 0
        alltypes = total // factorial(n)
        assert alltypes == {4: 1, 5: 3, 6: 19, 7: 150, 8: 2590}[n]
        print(n, alltypes, alltypes - int(n == 8))


def cycles(m, edges):
    roots = list(range(m))

    def find(i):
        while i != roots[i]:
            i = roots[i]
        return i

    for u, v in edges:
        roots[find(v)] = find(u)
    return len({find(u) for u in range(m)})


def factors(m):
    # Enumerate red 2-factors by processing vertices. No word identity used.
    E = {tuple(sorted((i, (i + j) % m))) for i in range(m) for j in (1, 2)}
    assert len(E) == 2 * m

    def gen(i, chosen, d):
        if i == m:
            a = cycles(m, chosen)
            b = cycles(m, E - chosen)
            return (-1) ** (m - b) * 2 ** (a + b)
        values = [v for u, v in E if u == i and d[v] < 2]
        ans = 0
        for subset in combinations(values, 2 - d[i]):
            nxt = d.copy()
            for v in subset:
                nxt[v] += 1
            ans += gen(i + 1, chosen | {(i, v) for v in subset}, nxt)
        return ans

    return gen(0, set(), [0] * m)


def formula(m):
    s = 8 * (m % 2)
    for t in range(1, m // 3 + 1, 2):
        num = m * comb(m - 2 * t - 1, t - 1)
        assert num % t == 0
        s += 2 ** (t + 2) * (num // t)
    return (-1) ** (m - 1) * s


if __name__ == "__main__":
    sizes()
    for m in range(5, 17):
        n = factors(m)
        assert n == formula(m) and n
        print("C^2", m, "D2", n)
