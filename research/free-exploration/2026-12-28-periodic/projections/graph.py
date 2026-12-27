"""Direct rational verification of the graph bounds after eliminating the high sector."""

from fractions import Fraction as Q
from functools import cache
from collections import defaultdict
from pathlib import Path
import argparse
from basis import check
from combine import FACTOR
from classes import Rows

GRID = 10**10
LAMBDA = Q(3, 4)
PRICE = Q("0.06376")
FLOOR = Q("4.46")
# Lowest omitted free energy for charge s=0, x, y, xy, z, xz, yz, xyz.
NEXT = (Q(6), Q(11, 2), Q(21, 4), Q(21, 4), Q(21, 4), Q(21, 4), Q(6), Q(21, 4))


def shift(R):
    b = FLOOR * R * R
    return b, 1 - R / LAMBDA, 54 * R * PRICE / LAMBDA - b


def coefficients(R, s, m, t, a):
    b, k, d = shift(R)

    def E(u):
        return (1 - t) * u + b - m

    def D(u):
        return (k - t) * u - d - m

    check(k > t and D(NEXT[s]) > 0 and a >= 0, ("complement", s, m, t))

    @cache
    def cost(idx):
        if not idx:
            return -R
        u, v = divmod(idx, 3)
        e = Q(u, 4)
        check(e >= NEXT[s], "high shell")
        y = a * E(e) - R
        return (
            a * a * E(e) - 2 * a * R - y * y / D(e),
            -R * a * a / 2 + R * a * y / D(e),
            -R * R * a * a / D(e),
        )[v]

    return E, cost


def margins(rows, R, s, m, t, a, maxiter=96, witness=None):
    E, cost = coefficients(R, s, m, t, a)

    @cache
    def correction(p):
        return sum((v * cost(z) for z, v in rows.patterns[p]), Q()) / FACTOR

    @cache
    def upper(p):
        return -((-GRID * abs(correction(p))) // 1)

    diag = {}
    off = {}
    n = 0
    for i, (sector, h, norm) in enumerate(rows.labels):
        if s != sector:
            continue
        count, p, neighbors = rows.blocks[i]
        n += count
        diag[i] = (GRID * (norm * E(Q(h, 4)) + correction(p))) // 1
        check(diag[i] > 0, ("negative diagonal", s, i))
        weights = defaultdict(int)
        for j, code, mult in neighbors:
            weights[j] += upper(code) * mult
        off[i] = list(weights.items())
    check(n > 0, "sector")
    w = {i: 1 for i in diag}
    for step in range(1, maxiter + 1):
        sums = {i: sum(x * w[j] for j, x in off[i]) for i in w}
        diff = {i: diag[i] * w[i] - sums[i] for i in w}
        if min(diff.values()) > 0:
            if witness is not None:
                for i, j in enumerate(rows.ids):
                    if j in w:
                        witness[i] = w[j]
            return (n, step, max(w.values()), min(diff[i] // w[i] for i in w))
        w = {i: max(w[i], 1 + sums[i] // diag[i]) for i in w}
    raise ArithmeticError(("dominance", s, R, m, t, a))


def test(rows, R, mu, t, c, alpha=None):
    if alpha is None:
        alpha = [".062", ".062", ".081", ".076", ".081", ".076", ".062"]
    print("endpoint", R, "thermal", mu, "neutral", t, c)
    for s in range(7):
        print("s", s, *margins(rows, R, s, mu, Q(), Q(alpha[s])))
    print("energy", *margins(rows, R, 0, c, t, Q(alpha[0])))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("rows", type=Path)
    ap.add_argument("numbers", nargs=4, type=Q)
    args = ap.parse_args()
    test(Rows.load(args.rows), *args.numbers)
