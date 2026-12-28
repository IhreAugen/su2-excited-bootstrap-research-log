"""Independent arithmetic: add the pressure rows, sweep two antidiagonals, test intervals."""

from pathlib import Path
import csv
import gzip
import sys
import json
from functools import cache

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / j) for j in ("kinetic", "half", "fullgram", "separate", "pairing")]
from direct import (  # noqa: E402
    slab,
    streams,
    matrix,
    form,
    P,
    x,
    Q,
    arb,
    exact,
    verify,
    sign,
    recover,
    large_box,
    coefficients,
    thermal,
    route,
)


def extend(p, N, H, W, d):
    start = HERE.parent / "longer"
    total = Q(0)
    with (
        (start / f"weights{d}.csv").open() as f,
        gzip.open(start / f"pressure{d}.txt.gz", "rt") as lines,
    ):
        for row, value in zip(csv.DictReader(f), lines, strict=True):
            idx, b = value.split()
            verify(row["id"] == idx and int(row["n"]) == d and int(row["multiplicity"]) > 0, "weights")
            total += int(row["multiplicity"]) * Q(b)
    verify(len(p) == d, "order")
    p.append(total)
    H[d, 0] = Q(0)
    for i in range(d - 1, -1, -1):
        j = d - 1 - i
        W[i, j] = H[i + 1, j] + sum(p[t] * N[i + 1 - t, j] for t in range(2, i + 2))
        H[i, j + 1] = W[i, j] - sum(p[t] * N[i, j + 1 - t] for t in range(2, j + 2))
    verify(H[0, d] == 0 and all(W[i, d - 1 - i] == W[d - 1 - i, i] for i in range(d)), "last column")


def short_data():
    p, N, H, W = slab(*streams(), 13)
    for d in [14, 15]:
        extend(p, N, H, W, d)
    N[7, 7] = H[7, 7] / (7 * 9)
    return p, N, H, W


def polynomials(A, B, J, R, loss, eps, t):
    p, N, H, W = A
    b = P(p[:15]) + loss * x**14 * (3 - 2 * x * x / R**2)
    v = [
        P([1]),
        x - x**7 / 250,
        x**2 - 29 * x**8 / 2500,
        x**3 - 2 * x**7 / 625,
        x**4 - 43 * x**8 / 1250,
        x**5 - 41 * x**7 / 500,
        x**6 - 207 * x**8 / 500,
    ]
    U = [
        P([1]),
        x - 7 * x**9 / 10000,
        x**2 - x**8 / 1000,
        x**3 - x**9 / 1000,
        x**4 + 53 * x**8 / 10000,
        x**5 - 87 * x**9 / 5000,
        x**6 - 171 * x**8 / 2500,
        x**7 - 149 * x**9 / 400,
    ]
    Y = v + [P([])]
    Z = [b * y for y in v]
    for j, c in enumerate(v):
        Y[j + 1] -= x * c
        for i in range(2, j + 2):
            Z[j + 1 - i] -= x * c * p[i]
    Y[0] = Z[0] = P([])
    X = Y.copy()
    for j in range(1, 7):
        X[j] += Z[j] * 5 / (14 * j)

    def action(a):
        return form(H, a) + b * form(N, a) - x * form(W, a)

    def metric(a):
        return form(H, a) + 2 * matrix(N, a, Z) + form(J, Z)

    # theta = 23/25. Multiply by 50 M t before testing positivity.
    M = 2 - t + 3 * R * R
    diff = metric([a - v for a, v in zip(Y, X, strict=True)])
    test = (
        50 * M * (t * action(v) - metric(Y)) + 46 * (action(X) - t * form(H, X)) - 575 * (M - t) * diff
    )
    _, S, K, C = B
    norm = form(S, U)
    e = form(K, U) - x * form(C, U)
    return [
        sign(b - Q(223, 50) * x**2, R, "floor", 2),
        sign(Q(227, 50) * x**2 - b, R, "cap", 2),
        sign(test, R, "penalty", 14),
        sign(norm, R, "norm"),
        sign(-e, R, "trial", 2),
        sign((2 * eps - 3 * b) * norm - 2 * e, R, "bias"),
    ]


def run(src):
    A, B, J = short_data(), large_box(), recover(6)
    book = json.loads((HERE.parent / "separate" / "paths.json").read_text())

    @cache
    def apply(s):
        (path,) = [p for p in book if exact(p["budget"]) == s]
        return exact(path["gap"]), route(path)

    print("R T cells for six checks delta_ceil_x1e12 periods gap")
    for line in list(csv.reader(src))[1:]:
        R, T, y, eps, s, g = map(exact, line)
        verify(min(R, T, y, eps, s, g) > 0, "positive")
        v = coefficients(R)
        m = polynomials(A, B, J, R, y, eps, v[3])
        d = arb(T * eps) + 3 * thermal(R, T, v) / 2
        gap, tests = apply(s)
        verify(d < s and g * T <= gap, "propagation")
        print(R, T, *m, (d * 10**12).ceil().unique_fmpz(), tests, g, flush=True)


if __name__ == "__main__":
    with (HERE / "table.csv").open() as f:
        run(f)
