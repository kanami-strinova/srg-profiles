"""Complete enumeration at tau=t=1, using only Python 3.10+ standard library.

At k=4 this computes every 16-by-16 inverse trace independently, without
using the algebra of strongly regular graphs. All divisions are exact.
"""

from fractions import Fraction
from itertools import combinations
from math import comb, sqrt

if not __debug__:
    raise RuntimeError("Do not disable assertions")


def adjacency(rook):
    V = [divmod(i, 4) for i in range(16)]
    steps = {(1, 0), (3, 0), (0, 1), (0, 3), (1, 1), (3, 3)}

    def adjacent(v, w):
        (x, y), (u, z) = v, w
        if rook:
            return v != w and (x == u or y == z)
        return ((x - u) % 4, (y - z) % 4) in steps

    return [[int(adjacent(i, j)) for j in V] for i in V]


def trace_inverse(A, S):
    """Bareiss elimination on a symmetric matrix and its shift derivative."""
    n = len(A)
    m = [
        [(7 + int(i in S) if i == j else -A[i][j]) for j in range(n)] for i in range(n)
    ]
    d = [[int(i == j) for j in range(n)] for i in range(n)]
    u, du = 1, 0
    for r in range(n - 1):
        v, dv = m[r][r], d[r][r]
        for i in range(r + 1, n):
            for j in range(i, n):
                a, b = m[r][i], m[r][j]
                x, dx = m[i][j], d[i][j]
                value, rem = divmod(x * v - a * b, u)
                assert rem == 0
                deriv, rem = divmod(
                    dx * v + x * dv - d[r][i] * b - a * d[r][j] - value * du, u
                )
                assert rem == 0
                m[i][j], d[i][j] = value, deriv
        u, du = v, dv
    return Fraction(d[-1][-1], m[-1][-1])


if __name__ == "__main__":
    R, H = adjacency(True), adjacency(False)
    for k in range(5):

        def mean(A, k=k):
            values = [trace_inverse(A, S) / 16 for S in combinations(range(16), k)]
            mu = sum(values) / len(values)
            if k == 4:
                variance = sum((v - mu) ** 2 for v in values) / len(values)
                print("Rook" if A is R else "Shrikhande", "design SD =", sqrt(variance))
                print(
                    "K4 count =",
                    sum(
                        all(A[i][j] for i, j in combinations(S, 2))
                        for S in combinations(range(16), 4)
                    ),
                )
            return mu

        a, b = mean(R), mean(H)
        print(
            k,
            comb(16, k),
            f"{float(a):.16g}",
            f"{float(b):.16g}",
            f"{float(a - b):.14e}",
        )
        assert (a == b) if k < 4 else (a > b)
    assert a - b == Fraction(
        2902147190618839401050983, 174342832034145640278052922812652522400
    )
    print("E4(R) =", a, "\nE4(Sh) =", b, "\nE4(R)-E4(Sh) =", a - b)
