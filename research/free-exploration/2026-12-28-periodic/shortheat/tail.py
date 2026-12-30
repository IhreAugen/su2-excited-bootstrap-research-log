"""All electric representations at r=1. Exact SU(2) row, prism and trace checks."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import ceil
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "ratios"))
from check import exponential, SCALE, demand

LAMBDA = 4
PRICE = Q("1.8905")
WEIGHTS = (68747, 55622, 46276, 39502, 35189, 42592)
LIFT = Q("4.47")
TAU = Q(4, 5)
N = 8
UNIT = 10**14
CUTS = [
    (Q(t), q)
    for t, q in [
        ("5", 197),
        ("5.25", 192),
        ("5.5", 188),
        ("5.75", 184),
        ("5.85", 182),
        ("6", 180),
    ]
]


def decay(t):
    return Q(exponential(Q(t))[1], SCALE)


def price():
    w = [Q(x, 100000) for x in WEIGHTS] + [Q(1), Q(1)]
    demand(all(0 < x <= 1 for x in w), "pair sign")
    for n, v in enumerate(w):
        prev = 1 / w[n - 1]
        a = ((n + 2) * v + n * prev) / (2 * (n + 1))
        b = (v - prev) / (n + 1)
        loss = LAMBDA * (a * a + Q(n * (n + 1), 8) * b * b) - Q(n * (n + 2), 4)
        demand(PRICE > loss, ("star", n))
        print("star", n, "scaled loss ceil", ceil(loss * 10**10))
    demand(w[-2:] == [1, 1], "constant tail")


def vacuum():
    sys.path.insert(0, str(ROOT / "eighth"))
    from moments8 import inputs

    v = (10000, 9998, 9996, 9988, 9989, 10042, 9914, 9347, 7730)

    def evaluate(M):
        return sum(x * y * M[i, j] for i, x in enumerate(v) for j, y in enumerate(v))

    for sign in range(3):
        _, gram, h, W = inputs(8, sign)[0]
        norm = evaluate(gram)
        demand(norm > 0, "norm")
        r = (evaluate(W) - evaluate(h)) / norm
        demand(r > LIFT, ("vacuum", sign))
        print("short trial", sign, "negative energy floor", r * 10**10 // 1)


def radial():
    # Signed characters require a uniform error, not just rounding coefficients up.
    coef = [decay(TAU * n * (n + 2) / 4) for n in range(N + 1)]
    a = [ceil(c * UNIT) for c in coef]
    start = N + 1
    ratio = Q((start + 2) ** 2, (start + 1) ** 2) * decay(TAU * (2 * start + 3) / 4)
    demand(ratio < 1, "tail")
    tail = (start + 1) ** 2 * decay(TAU * start * (start + 2) / 4) / (1 - ratio)
    # With this scale the rational exponential enclosure is less than 1 grid unit wide.
    demand(
        all(
            Q((hi - lo) * UNIT, SCALE) < 1
            for lo, hi in [exponential(TAU * n * (n + 2) / 4) for n in range(N + 1)]
        ),
        "exp rounding",
    )
    a[0] += ceil(tail * UNIT) + 2 * sum((n + 1) ** 2 for n in range(N + 1))
    return a


def fusion(a, b):
    return range(abs(a - b), a + b + 1, 2)


def prism(a):
    # D is the squared radial bond in character coordinates, scale UNIT^2.
    size = 2 * N + 1
    idx = range(size)
    D = [[0] * size for _ in idx]
    for m, n in product(range(len(a)), repeat=2):
        for i, j in product(fusion(m, n), repeat=2):
            D[i][j] += a[m] * a[n]
    # B[k] = L_k D, with (L_k)_ij = Haar(chi_i chi_j chi_k).
    B = [
        [[sum(D[v][j] for v in fusion(k, i) if v < size) for j in idx] for i in idx]
        for k in idx
    ]
    w = {}
    for i, j in combinations_with_replacement(idx, 2):
        xy = [
            [sum(x * y for x, y in zip(row, col)) for col in zip(*B[j])] for row in B[i]
        ]
        for k in range(j, size):
            if (i + j + k) % 2:
                continue
            t = sum(xy[l][m] * B[k][m][l] for l, m in product(idx, repeat=2))
            for key in set(permutations((i, j, k))):
                w[key] = t
    # Contract the three doubled short bonds, one leg per rotation.
    z = w
    for _ in range(3):
        z = {
            (j, k, i): sum(D[i][l] * z.get((l, j, k), 0) for l in idx)
            for i, j, k in product(idx, repeat=3)
            if not (i + j + k) % 2
        }
    I = Q(sum(z[key] * v for key, v in w.items()), UNIT**18)
    return I**3


def main():
    price()
    vacuum()
    z = prism(radial())
    demand(z * decay(Q("28.24")) < 1, "free ceiling")
    print("free prism upper ceil", ceil(z))
    slope = 1 - Q(1, LAMBDA)
    charge = 54 * PRICE / LAMBDA - LIFT
    for T, q in CUTS:
        # first q kept in the bound, not the last q removed
        t = T * slope - TAU
        net = t * q / 4 - T * charge
        demand(t > 0 and net > 0, ("slope", T))
        risk = z * decay(net)
        demand(risk < Q("1e-5"), ("tail", T, q))
        print("time", T, "from q", q, "upper ceil x1e12", ceil(risk * 10**12))
    q = 196
    net = (5 * slope - TAU) * q / 4 - 5 * charge
    demand(z * Q(exponential(net)[0], SCALE) > Q("1e-5"), "failed cutoff")
    print("control T=5 q=196 prism bound exceeds 1e-5")


if __name__ == "__main__":
    main()
