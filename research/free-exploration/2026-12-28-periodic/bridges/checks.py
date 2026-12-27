"""Exact finite swaps, two negative controls and a full free-gauge heat check."""

from itertools import product
from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from check import SCALE, exponential, demand  # noqa:E402


def multiply(a, b):
    return [
        [sum(x * y for x, y in zip(row, col, strict=True)) for col in zip(*b, strict=True)] for row in a
    ]


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def swap(K, n, h):
    """Cycle of length n. Split after h consecutive kernels."""

    def power(j):
        w = K
        for _ in range(j - 1):
            w = multiply(w, K)
        return w

    indices = range(len(K))
    A, B = power(h), power(n - h)
    z = tr(power(n))
    exact = Q(tr(power(2 * n)), z * z)
    direct = Q()
    bad = 0
    for x, y, u, v in product(indices, repeat=4):
        a = A[x][y] * A[u][v]
        b = B[x][y] * B[u][v]
        c = A[x][v] * A[u][y]
        d = B[x][v] * B[u][y]
        term = (a - c) * (b - d)
        local = Q(term, a * b + c * d)
        demand(local <= 1, "swap")
        direct += Q(a * b, z * z) * local
        bad += int(local < 0)
    demand(direct == 1 - exact, "contraction")
    return exact, bad


def binary():
    k = [[2, 1], [1, 2]]
    even, b = swap(k, 2, 1)
    odd, c = swap(k, 3, 1)
    demand(not b + c, "positive two-state")
    # p(K,K^2)=[[10,4],[4,10]]/28, so sqrt(p) has squared determinant (6/28)^2.
    purity = 1 - 2 * Q(6, 28) ** 2
    demand(0 < purity < odd, "strict odd correction")
    print("two states: even", even, "odd", odd, "odd affinity", purity)
    # even p=[[4,1],[1,4]]/10. exp(5I)=(8/5)^4 (2/5).
    rhs = Q(8, 5) ** 4 * Q(2, 5)
    demand(even**5 * rhs < 1, "unit mutual-information coefficient")
    print("exp(5 I) P^5", even**5 * rhs, "less than one")


def mixed():
    k = [[1, 1, 1], [1, 5, 2], [1, 2, 5]]
    # Sylvester's criterion.
    a, b, c = k[0]
    _, d, e = k[1]
    _, _, f = k[2]
    pivots = (a, a * d - b * b, a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b)
    demand(min(pivots) > 0, "positive definite")
    m = multiply(k, k)

    def minor(h):
        return h[0][0] * h[1][2] - h[0][2] * h[1][0]

    demand(minor(k) * minor(m) < 0, "opposite minor signs")
    print("three states: principal determinants", *pivots, "mixed minors", minor(k), minor(m))
    for n in range(2, 9):
        for h in range(1, n):
            w, bad = swap(k, n, h)
            demand(0 < w <= 1 and (h * 2 != n or bad == 0), "purity")
            if n == 3 and h == 1:
                demand(bad > 0, "negative local term")
                print("odd purity", w, "negative cells", bad)
    print("all 28 cuts checked")


def free():
    # A nonbacktracking circuit of length m has at most 6V 5^(m-1) rooted paths.
    # Use s=T*3/4 and T=8. All omitted coefficients nonnegative.
    x = Q(exponential(Q(6))[1], SCALE)

    def bound(volume, girth):
        rho = 6 * volume * 5 ** (girth - 1) * x**girth / (1 - 5 * x)
        demand(5 * x < 1 and rho < 1, "summable")
        return rho / (1 - rho)

    a, b = bound(18, 2), bound(27, 3)
    cost = Q(3, 2) * a + b
    demand(cost < Q(".006"), "short precursor")
    print("free at T=8: ceil x1e12 costs", *(-(-t * 10**12 // 1) for t in (a, b, cost)))
    import json

    sys.path.insert(0, str(HERE.parent / "rotations"))
    from integer import verify

    (route,) = [
        r
        for r in json.loads((HERE.parent / "rotations" / "paths.json").read_text())
        if Q(r["budget"]) == Q(".006")
    ]
    verify(route)
    print("free physical m_L lower", Q(route["gap"]) / 8)


if __name__ == "__main__":
    binary()
    mixed()
    free()
