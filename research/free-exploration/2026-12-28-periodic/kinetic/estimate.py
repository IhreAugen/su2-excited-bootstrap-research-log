"""Uniform two-box bounds with the inverse electric moment and a spectral chord."""

from pathlib import Path
from fractions import Fraction as Q
from functools import cache
import csv
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / p) for p in ("pairing", "fullgram", "half", "separate")]
from shift import tensor, small, need  # noqa: E402
from seventh import cube  # noqa: E402
from uniform import Poly, mon, r, trial, bilinear, supports, tail  # noqa: E402
from prove import paths, verify  # noqa: E402

SHORT = ["0", ".038", ".026", ".093", ".125", ".57"]
LONG = ["0", ".0007", ".001", ".001", "-.0053", ".0174", ".0684", ".3725"]


@cache
def matrices():
    return small(), cube(3), tensor(5)


def comparison(left, right, J, a, u, b, R, t, theta):
    """Return unscaled polynomials and the leading powers to remove."""
    p, N, H, W = left
    k = len(a) - 1
    need(0 < t < 1 and 0 <= theta < 1 and R > 0 and a[0] == u[0] == Poly(1), "parameters")
    B = 2 - t + 3 * R * R
    v = a + [Poly(0)]
    Y = [Poly(0)] + [v[i] - r * v[i - 1] for i in range(1, k + 2)]
    Z = [Poly(0)] + [
        b * v[i] - r * sum(p[j] * v[i + j - 1] for j in range(2, k + 2 - i)) for i in range(1, k + 2)
    ]
    need(not any(Z[-1]), "support")
    L = [Poly(0)] + [Z[i] * Q(5, 14 * i) for i in range(1, k + 2)]
    X = [u0 + y for u0, y in zip(L, Y, strict=True)]

    def square(M, v):
        return bilinear(M, v, v)

    def form(v):
        return square(H, v) - r * square(W, v) + b * square(N, v)

    common = square(J, Z)
    norm = square(H, Y) + 2 * bilinear(N, Y, Z) + common
    err = square(H, L) - 2 * bilinear(N, L, Z) + common
    rebate = theta / B * (form(X) - t * square(H, X) - (B - t) * err / (1 - theta))
    remainder = (norm - rebate) / t
    _, g, h, w = right
    nn = square(g, u)
    reward = r * square(w, u) - square(h, u)
    return [
        (b - Q("4.46") * r * r, 2),
        (Q("4.54") * r * r - b, 2),
        (form(a) - remainder, 2 * k + 2),
        (nn, 0),
        (reward, 2),
        (reward - Q(3, 2) * b * nn, 0),
    ]


def polys(R, loss, theta=Q(9, 10)):
    A, C, J = matrices()
    b = Poly(A[0][:13]) + loss * mon(12) * (3 - 2 * r * r / (R * R))
    specs = comparison(A, C, J, trial(5, SHORT), trial(7, LONG), b, R, supports(R)["slope"], theta)
    return [f.drop(m) for f, m in specs]


def prove(test, R, eps):
    minima = [min(f.bernstein(R)) for f in test[:-1] + [test[-1] + eps * test[3]]]
    for i, v in enumerate(minima):
        need(v > 0, ("polynomial", R, i, v))
    return minima


def run(filename):
    table = paths()
    print("R T floor cap dual norm trial bias (floors x1e12) delta_ceil_x1e12 gap")
    checked = set()
    with filename.open() as f:
        for row in list(csv.reader(f))[1:]:
            R, T, loss, eps, s, g = map(Q, row)
            need(min(R, T, loss, eps, s, g) > 0 and R <= Q(".64"), "domain")
            m = prove(polys(R, loss), R, eps)
            d = T * eps + Q(3, 2) * sum(tail(R, T))
            (path,) = [p for p in table if Q(p["budget"]) == s]
            need(d < s and g * T <= Q(path["gap"]), ("transfer", R))
            if s not in checked:
                verify(path)
                checked.add(s)
            print(R, T, *(v * 10**12 // 1 for v in m), -(-d * 10**12 // 1), g, flush=True)


if __name__ == "__main__":
    run(HERE / "table.csv")
