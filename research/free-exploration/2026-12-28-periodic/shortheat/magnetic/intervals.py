"""Trial for the vacuum and exact residual on the complement of constants.
Retain all nonconstant q=12 directions, including the whole plaquette space.
"""

from fractions import Fraction as Q
import json
from math import ceil
from signs import HERE, moments, need


def trials():
    return json.loads((HERE / "trials.json").read_text())


def certified():
    yield Q("2.0050344"), Q("2.0077152")
    for lo, hi, v, a in trials():
        yield Q(lo, 10**6), Q(hi, 10**6)


def form(mat, x):
    return sum(r * x[i] * x[j] for (i, j), r in mat.items())


def verify(j, record):
    L, B, v, u = record
    lo, b = Q(L, 10**6), Q(B, 10**6)
    need(0 < lo < b and len(v) == 8 and len(u) == 7 and u[0] == v[0] == 10**9)
    u = list(u) + [0]
    p, N, H, W, C = moments.data(HERE / f"m{j}.txt")
    # Exact coefficients, without fitting on the computed variational estimate.
    first = form(W, v) - form(H, v) - lo * form(N, v)
    need(first > 0, "trial")
    scalar = form(H, u) - form(W, u) + b * form(N, u)
    s = b - 2 + Q("1.04723")
    need(s > 0 and scalar > 0, "sign")
    energies = sorted({q for i, k, q in C if q > 0})
    for q in [0] + energies:
        gram = {(i, k): r for (i, k, e), r in C.items() if e == q}
        if q == 0:
            need(gram == {(0, 0): 1}, "constant")
        else:
            moments.rank(
                {(a, k): gram.get((a, k), Q()) for a in range(8) for k in range(8)},
                range(8),
            )
    total = Q()
    for q in energies:
        residual = [0] + [
            (u[i] - u[i - 1]) * Q(q, 4)
            + b * u[i]
            - sum(p[k + 1 - i] * u[k] for k in range(i + 1, 7))
            for i in range(1, 8)
        ]
        norm = sum(
            z * residual[i] * residual[k] for (i, k, e), z in C.items() if e == q
        )
        need(norm >= 0, "norm", j, q)
        total += norm
    need(s * scalar > total, "Schur", j)
    print(
        "class endpoints x1e6", j, L, B, "levels", len(energies), "max", max(energies)
    )
    print(
        "trial surplus floor x1e12",
        first // 10**6,
        "room floor loss ceil x1e12",
        scalar // 10**6,
        ceil(total / (s * 10**6)),
        "net floor",
        (scalar - total / s) // 10**6,
    )


if __name__ == "__main__":
    records = trials()
    need(len(records) == 3)
    for i, r in enumerate(records, 1):
        verify(i, r)
