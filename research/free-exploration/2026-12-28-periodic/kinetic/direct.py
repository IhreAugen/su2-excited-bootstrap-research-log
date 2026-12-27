"""Second certificate. Coordinate polynomials, explicit powers and interval subdivision."""

from pathlib import Path
from tempfile import TemporaryDirectory
import sys
import json
import csv
from contextlib import redirect_stdout
from io import StringIO

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / k) for k in ("half", "fullgram", "pairing", "separate")]
from audit_half import (  # noqa: E402
    coefficients,
    thermal,
    slab,
    streams,
    exact,
    verify,
    P,
    x,
    Q,
    arb,
    sign,
    form,
    matrix,
)
from transform import recover  # noqa: E402
from seventh import prepare, audit as big  # noqa: E402
from products import audit as route  # noqa: E402


def check_polys(A, B, J, R, loss, eps, t):
    p, N, h, W = A
    b = P(p[:13]) + loss * x**12 * (3 - 2 * x * x / R**2)
    v = [
        P([1]),
        x - 19 * x**7 / 500,
        x**2 - 13 * x**6 / 500,
        x**3 - 93 * x**7 / 1000,
        x**4 - x**6 / 8,
        x**5 - 57 * x**7 / 100,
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
    # Collect the coefficient of each wave from the columns of (G+b) rather than from its rows.
    Y = v + [P([])]
    Z = [b * y for y in v]
    for j, c in enumerate(v):
        Y[j + 1] -= x * c
        for i in range(2, j + 2):
            Z[j + 1 - i] -= x * c * p[i]
    Y[0] = Z[0] = P([])
    X = Y.copy()
    for j in range(1, 6):
        X[j] += Z[j] * 5 / (14 * j)

    def action(a):
        return form(h, a) + b * form(N, a) - x * form(W, a)

    potential = form(J, Z)

    def metric(a):
        return form(h, a) + 2 * matrix(N, a, Z) + potential

    # The residual penalty is now formed directly on the difference of two vectors.
    deviation = metric([y - w for y, w in zip(Y, X, strict=True)])
    radius = 2 - t + 3 * R * R
    test = (
        10 * radius * (t * action(v) - metric(Y))
        + 9 * (action(X) - t * form(h, X))
        - 90 * (radius - t) * deviation
    )
    _, S, K, M = B
    norm = form(S, U)
    e = form(K, U) - x * form(M, U)
    return [
        sign(b - Q(223, 50) * x**2, R, "floor", 2),
        sign(Q(227, 50) * x**2 - b, R, "cap", 2),
        sign(test, R, "penalty", 12),
        sign(norm, R, "norm"),
        sign(-e, R, "trial", 2),
        sign((2 * eps - 3 * b) * norm - 2 * e, R, "bias"),
    ]


def large_box():
    with TemporaryDirectory() as d, redirect_stdout(StringIO()):
        work = Path(d)
        prepare(work)
        return big(work, 3)


def run():
    A = slab(*streams(), 13)
    J = recover(5)
    B = large_box()
    entries = json.loads((HERE.parent / "separate" / "paths.json").read_text())
    print("R T cells for six checks delta_ceil_x1e12 periods gap")
    with (HERE / "table.csv").open() as f:
        for line in list(csv.reader(f))[1:]:
            R, T, loss, eps, s, g = map(exact, line)
            verify(min(R, T, loss, eps, s, g) > 0, "domain")
            v = coefficients(R)
            parts = check_polys(A, B, J, R, loss, eps, v[3])
            d = arb(T * eps) + 3 * thermal(R, T, v) / 2
            (path,) = [p for p in entries if exact(p["budget"]) == s]
            verify(d < s and T * g <= exact(path["gap"]), "target")
            print(R, T, *parts, (d * 10**12).ceil().unique_fmpz(), route(path), g, flush=True)


if __name__ == "__main__":
    run()
