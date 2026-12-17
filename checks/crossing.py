"""Exact GP comparison for the 8th anchor of grid6.json (mask 0 versus 128).

Run python check6.py first to check the small-support certificate.
Only standard Python 3.10+ modules are used. Decimal values are display only.
"""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from math import comb, lcm

from check6 import read

K = 6
pairs = list(combinations(range(K), 2))
idx = {e: i for i, e in enumerate(pairs)}
# C_6^2 = K_6 minus the three opposite pairs.
B = sum(1 << a for a, (i, j) in enumerate(pairs) if j - i != 3)


@lru_cache(None)
def weights():
    mappings = [
        [1 << idx[tuple(sorted((p[i], p[j])))] for i, j in pairs]
        for p in permutations(range(K))
    ]
    seen = set()
    result = []
    for m in range(1 << 15):
        if m in seen:
            continue
        on = [j for j in range(15) if m >> j & 1]
        orbit = {sum(mapping[j] for j in on) for mapping in mappings}
        seen.update(orbit)
        result.append((m, sum((-1) ** ((g & B).bit_count()) for g in orbit)))
    assert len(seen) == 1 << 15 and len(result) == 156
    assert sum(v for _, v in result) == 0
    return result


def trace_pair(M, N):
    """tr(M^(-1) N) by fraction-free determinant differentiation."""
    prev, dp = 1, 0
    for i in range(K - 1):
        w, dw = M[i][i], N[i][i]
        for j in range(i + 1, K):
            for k in range(j, K):
                p, r = divmod(M[j][k] * w - M[i][j] * M[i][k], prev)
                assert not r
                dp1, r = divmod(
                    N[j][k] * w
                    + M[j][k] * dw
                    - N[i][j] * M[i][k]
                    - M[i][j] * N[i][k]
                    - p * dp,
                    prev,
                )
                assert not r
                M[j][k], N[j][k] = p, dp1
        prev, dp = w, dw
    return Q(N[-1][-1], M[-1][-1])


def delta(q, t, tau=1):
    t = Q(t)
    tau = Q(tau)
    n = q * q
    d = q * (q - 1) // 2
    mu = q * (q - 2) // 4
    u = 1 + tau * d
    D = u * u - tau * tau * (d - mu)
    a = u / D
    b = tau / D
    g = (1 - a - d * b) / n
    aa = a * a + (d - mu) * b * b
    bb = 2 * a * b
    gg = (1 - aa - d * bb) / n
    vals = [1 + t * a, t * b, t * g, -t * aa, -t * bb, -t * gg]
    scale = lcm(*(x.denominator for x in vals))
    A, B0, C, U, V, X = [int(x * scale) for x in vals]
    total = Q(0)
    for graph, weight in weights():
        if not weight:
            continue
        M = [[A * (i == j) + C for j in range(K)] for i in range(K)]
        N = [[U * (i == j) + X for j in range(K)] for i in range(K)]
        for k, (i, j) in enumerate(pairs):
            if graph >> k & 1:
                M[i][j] += B0
                N[i][j] += V
        total += weight * trace_pair(M, N)
    return total * Q(2 * q**K, 2**15 * n * comb(n, K))


def decimal(x):
    with localcontext() as ctx:
        ctx.prec = 12
        return Decimal(x.numerator) / Decimal(x.denominator)


if __name__ == "__main__":
    rows, anchors = read()
    assert len(rows) == 32 and anchors[7] == (7, 12)
    print("q=32, tau=1, base minus mask 128. All signs exact.")
    for s in ["1", "4", "4.10", "4.12", "4.13", "4.15", "5", "10"]:
        z = delta(32, s)
        print(s, "positive" if z > 0 else "negative" if z < 0 else "zero", decimal(z))
    lo, hi = Q(4), Q(5)
    assert delta(32, lo) > 0 > delta(32, hi)
    # Bisection only isolates a sign change. It does not presume uniqueness.
    for _ in range(22):
        mid = (lo + hi) / 2
        if delta(32, mid) > 0:
            lo = mid
        else:
            hi = mid
    assert delta(32, lo) > 0 > delta(32, hi)
    assert (lo, hi) == (Q(9831685, 2097152), Q(19663371, 4194304))
    print("Exact endpoints", lo, hi)
    print("Bisection", decimal(lo), decimal(hi))
