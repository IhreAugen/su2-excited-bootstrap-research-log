"""One trial vector rules out the old common floor at T<=6, regardless of
the graph cutoff. Separate Ritz diagnostics for two different projections.
"""

from fractions import Fraction as Q
from pathlib import Path
import sys
import json
from math import ceil

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sector_heat import inputs, SHIFT, decay, need

SHIFT0 = Q("4.47")
BASE = 54 * Q(".0836548")
X = Q(json.loads((HERE.parents[1] / "trace60/path775.json").read_text())["start"])
VECTOR = [0, 100, 146, 178, 202, 224, 238, 237, 204]


def positive(M):
    # Symmetric Schur complements on rational entries. A nonpositive pivot
    # is a test that strict positive definiteness has failed.
    n = len(M)
    A = [row[:] for row in M]
    for k in range(n):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            t = A[i][k] / A[k][k]
            for j in range(k + 1, n):
                A[i][j] -= t * A[k][j]
    return True


def estimate(N, H, W, j, k):
    ids = [i for i in range(9) if i != k]

    def block(A):
        def element(i, r):
            a = N[i, k] / N[k, k]
            b = N[r, k] / N[k, k]
            return A[i, r] - a * A[k, r] - b * A[i, k] + a * b * A[k, k]

        return [[element(i, r) for r in ids] for i in ids]

    n, h, w = map(block, [N, H, W])
    need(positive(n), "Gram")

    def test(t):
        m = Q(t, 10**6) - SHIFT0
        return positive(
            [
                [a - b - m * u for a, b, u in zip(x, y, z, strict=True)]
                for x, y, z in zip(h, w, n, strict=True)
            ]
        )

    L, U = 0, 4500000
    need(test(L) and not test(U))
    while U - L > 1:
        t = (U + L) // 2
        if test(t):
            L = t
        else:
            U = t
    print("Ritz floor plus 4.47 x1e6", j, k, L, U)
    return L, U


def rational(j):
    _, N, H, W = inputs(8, j)[0]
    need(N[0, 0] == 1 and all(N[0, i] == 0 for i in range(1, 9)))
    need(all(W[0, i] == 3 * N[1, i] for i in range(9)) and N[1, 1] == Q(3, 2))

    def form(A):
        return sum(VECTOR[i] * VECTOR[k] * x for (i, k), x in A.items())

    n = form(N)
    need(n > 0)
    m = SHIFT0 + (form(H) - form(W)) / n
    need(m + SHIFT[j] < Q(".946") and m + BASE - SHIFT0 < Q(".993"))
    print(
        "trial",
        j,
        "ceil x1e9",
        *(ceil(u * 10**9) for u in [m, m + SHIFT[j], m + BASE - SHIFT0]),
    )
    intervals = [estimate(N, H, W, j, k) for k in (0, 1)]
    return m, intervals


def independent(j, m, intervals):
    from cross_sector_heat import recover
    from flint import fmpq_mat as R, fmpq as F

    _, N, H, W = recover("A", j, 8)[0]

    def matrix(T):
        return R(9, 9, [T[a, b] for a in range(9) for b in range(9)])

    B = matrix(N)
    A = matrix(H) - matrix(W) + F(447, 100) * B
    u = R([VECTOR])
    need(
        F(m.numerator, m.denominator)
        == (u * A * u.transpose())[0, 0] / (u * B * u.transpose())[0, 0]
    )
    for k, (lo, hi) in enumerate(intervals):
        # Kernel basis without division. Compare signs of the characteristic
        # coefficients for the two projected matrix pencils.
        rows = []
        for a in range(9):
            if a == k:
                continue
            row = [F(0)] * 9
            row[a] = B[k, k]
            row[k] = -B[k, a]
            rows.append(row)
        M = R(rows)

        def good(x):
            T = M * (x * B - A) * M.transpose()
            need(T == T.transpose())
            return all(a > 0 for a in T.charpoly().coeffs())

        need(good(F(lo, 10**6)) and not good(F(hi, 10**6)), "Ritz")
    print("PASS second Gram assembly and characteristic polynomials", j)


def main():
    need(X == Q("4.168298720465"))
    for j in range(3):
        v, b = rational(j)
        if "--alternate" in sys.argv:
            independent(j, v, b)
    m = Q(".993")
    early = 6 * decay(6 * m - X, False)
    lower = decay(6 * m, False)
    single = decay(6 * Q(".946"), False)
    need(early > Q("1.002") and 2 * lower > Q(".00517") and single > Q(".003427"))
    print("times 1e9 down, early 4 and 90, plus two, plus one current shift")
    print(*(a * 10**9 // 1 for a in [early, early * 90 / 4, 2 * lower, single]))
    if "--alternate" in sys.argv:
        from flint import arb, ctx

        ctx.prec = 160
        a = arb(993) / 1000
        f = 6 * (arb(4168298720465) / 10**12 - 6 * a).exp()
        need(
            f > arb("1.002")
            and 2 * (-6 * a).exp() > arb(".00517")
            and (-6 * arb(946) / 1000).exp() > arb(".003427")
        )
        print("Arb four terms", f.str(14))


if __name__ == "__main__":
    main()
