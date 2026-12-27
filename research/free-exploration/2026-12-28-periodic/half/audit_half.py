"""Independent energy, heat and propagation checks. This file uses the graph
supports as input. The dominance and Schur programs check their endpoints."""

from collections import Counter
from functools import cache
from pathlib import Path
import csv
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path[:0] = [str(ROOT / f) for f in ("fifth", "rotations")]
from inputs5 import streams  # noqa: E402
from intervals import Q, P, x, slab, large, form, sign, matrix, exact, verify, arb  # noqa: E402
from balls import audit  # noqa: E402


def coefficients(R):
    # Minimise each chord directly, including a possible interior minimum.
    rows = [(Q(0), [Q(3, 2), Q(9, 4), Q(15, 4), Q(1)])]
    with (ROOT / "recouple" / "parameters.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            r, *v = map(exact, row)
            rows.append((r, v))
    out = rows[0][1].copy()
    for (l0, A), (l1, B) in zip(rows, rows[1:]):
        if R <= l0:
            break
        end = min(Q(1), (R - l0) / (l1 - l0))
        for i in range(4):
            c = Q(223, 50) * (l1 - l0) ** 2 / (3 if i == 3 else 1)
            slope = B[i] - A[i] - c
            mid = max(Q(0), min(end, -slope / (2 * c)))
            out[i] = min(out[i], A[i] + slope * mid + c * mid**2)
    verify(0 < R <= rows[-1][0] and 0 < out[0] <= out[1] <= out[2] and out[3] > 0, "supports")
    return out


def energy(short, box, R, loss, eps, t):
    p, g, h, w = short
    v = [
        P([1]),
        x - Q(9, 200) * x**7,
        x**2 - Q(3, 100) * x**6,
        x**3 - Q(103, 1000) * x**7,
        x**4 - x**6 / 8,
        x**5 - Q(13, 20) * x**7,
    ]
    b = P(p[:13]) + loss * x**12 * (3 - 2 * x**2 / R**2)
    y = v + [P([])]
    z = [b * a for a in y]
    for j, rj in enumerate(v):
        y[j + 1] -= x * rj
        for i in range(2, j + 2):
            z[j + 1 - i] -= p[i] * x * rj
    y[0] = z[0] = P([])
    u = [a / t for a in y]
    dual = 2 * (matrix(h, u, y) + matrix(g, u, z)) - t * form(h, u) + form(g, z) / (3 * t)
    val = form(h, v) - x * form(w, v) + b * form(g, v)
    _, N, H, W = box
    xi = [
        P([1]),
        x - x**7 / 500,
        x**2 - x**8 / 200,
        x**3,
        x**4 - Q(3, 100) * x**8,
        x**5 - Q(19, 250) * x**7,
        x**6 - Q(213, 500) * x**8,
    ]
    nn = form(N, xi)
    reward = x * form(W, xi) - form(H, xi)
    return [
        sign(b - Q(223, 50) * x**2, R, "floor", 2),
        sign(val - dual, R, "completion", 12),
        sign(nn, R, "norm"),
        sign(reward, R, "trial", 2),
        sign(2 * reward - (3 * b - 2 * eps) * nn, R, "pressure"),
    ]


@cache
def counts():
    # Ihara determinant: (1-x^2)^36 times det(I-xA+5x^2 I).
    # The parallel links appear as adjacency multiplicity two.
    trace = [36 * (1 + (-1) ** n) for n in range(24)]
    for a in (2, -2):
        for b in (2, -1, -1):
            for c in (2, -1, -1):
                t = a + b + c
                x0, x1 = 2, t
                for n in range(1, 24):
                    trace[n] += x1
                    x0, x1 = x1, t * x1 - 5 * x0
    m = [0] * 24
    log = [0] * 24
    count = [1]
    for k in range(1, 24):
        for d in range(1, k + 1):
            if k % d:
                continue
            # Invert the primitive-cycle trace relation by inclusion-exclusion.
            mult = d
            mu = 1
            for p in range(2, d + 1):
                if mult % p:
                    continue
                mult //= p
                mu = -mu
                if mult % p == 0:
                    mu = 0
                    break
            for j in range(d, k + 1, d):
                if k % j == 0:
                    m[k] += Q(mu * trace[j // d], 2 * j)
        verify(int(m[k]) == m[k] and m[k] >= 0, "primitive integrality")
        log[k] = sum(d * m[d] for d in range(1, k + 1) if k % d == 0)
        count.append(sum(log[d] * count[k - d] for d in range(1, k + 1)) / k)
    total = Counter()
    with (ROOT / "recouple" / "census.txt").open() as f:
        for line in f:
            _, e, _, _, z = map(int, line.split())
            total[e] += z
    short = sum(count[1:11]) - sum(total.values())
    verify(short >= 0, "hidden")
    a = sum(v / Q(10) ** k for k, v in enumerate(m)) + Q(216 * 5**23, 10**24)
    verify(0 < a < 1, "majorant")
    return count, short, 1 / (1 - a), total


def thermal(R, T, supports):
    co, hidden, C, g = counts()
    x = (arb(T) * (Q(10, 9) * R - 1) * Q(3, 4)).exp()
    verify(0 < x <= arb(1) / 10, "radius")
    v = arb(C) * 10**24
    for a in reversed(co[11:]):
        v = v * x + a
    high = Q(33, 4) * (1 - Q(10, 9) * R) - Q(29229, 5000) * R + Q(223, 50) * R**2
    verify(high > 0 and R <= Q(16, 25), "high")
    u = (v + hidden) * (-arb(T) * high).exp()
    for e, m in g.items():
        u += m * (-arb(T) * supports[int(e > 6) + int(e > 12)]).exp()
    return u


def run():
    A = slab(*streams(), 13)
    B = large()
    paths = json.loads((ROOT / "rotations" / "paths.json").read_text())
    print("R T subdivisions delta_ceil_x1e12 periods gap")
    with (HERE / "table.csv").open() as f:
        for row in list(csv.reader(f))[1:]:
            R, T, loss, eps, s, g = map(exact, row)
            verify(min(loss, eps, s, T, g) > 0, "input")
            a = coefficients(R)
            pieces = energy(A, B, R, loss, eps, a[3])
            err = thermal(R, T, a)
            delta = arb(T * eps) + 3 * err / 2
            (path,) = [p for p in paths if exact(p["budget"]) == s]
            verify(delta < s and T * g <= exact(path["gap"]), "gap")
            print(R, T, *pieces, (10**12 * delta).ceil().unique_fmpz(), audit(path), g, flush=True)


if __name__ == "__main__":
    run()
