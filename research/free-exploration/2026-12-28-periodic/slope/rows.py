"""Expand every original neutral channel before taking absolute values.
The trial U is multiplied by a common 39/500. All row tests use integers.
"""

from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from functools import cache
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "projections"))
from combine import Catalog, FACTOR  # noqa:E402


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def test(book, rows):
    neutral = [i for i, q in enumerate(book.labels) if q[0] == 0]
    check(len(neutral) == 849, "columns")
    print("R minimum relative row margin floor x1e12")
    for (radius, weights), cent in zip(rows, (40, 45, 50, 55, 57), strict=True):
        r = Q(cent, 100)
        check(Q(radius) == r and all(type(i) is int and i > 0 for i in weights), "witness")
        w = dict(zip(neutral, weights, strict=True))
        # m=0. Express E-D by the coefficient of the star bound.
        a = Q(39, 500)
        cost = Q(797, 12500) * 72 * r
        b = Q(223, 50) * r * r
        tau = 1 - 4 * r / 3 + (b - cost - Q(1, 20)) / 6
        q = {0: -r}
        for h4 in range(24, 85):
            h = Q(h4, 4)
            D = Q(1, 20) + (h - 6) * (cost - b + Q(1, 20)) / 6
            E = (1 - tau) * h + b
            U = 4 * r * h / 3 + cost
            check(D > 0 and E - D == U, "complement")
            # Terms in 1, a, a^2 after multiplying the Schur term by D.
            q[3 * h4] = (-r * r + 2 * a * r * U - a * a * E * U) / D
            q[3 * h4 + 1] = (-a * r * r + a * a * r * (U + D / 2)) / D
            q[3 * h4 + 2] = -a * a * r * r / D
        den = lcm(4 * tau.denominator, b.denominator, *(z.denominator for z in q.values()))
        qq = {u: int(z * den) for u, z in q.items()}
        diag = {
            i: int((Q(book.labels[i][1], 4) * (1 - tau) + b) * den) * book.labels[i][2] * FACTOR * w[i]
            for i in neutral
        }

        @cache
        def term(code):
            return sum(qq[k] * n for k, n in book.patterns[code])

        for i, j, c in book.pairs:
            if i not in w:
                continue
            z = term(c)
            if i == j:
                diag[i] += z * w[i]
            else:
                diag[i] -= abs(z) * w[j]
                diag[j] -= abs(z) * w[i]
        check(min(diag.values()) > 0, "dominance")
        print(r, min(z * 10**12 // (w[i] * FACTOR * den) for i, z in diag.items()))
    print("PASS", len(rows) * len(neutral), "rows")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("catalog", type=Path)
    opt = cli.parse_args()
    test(Catalog.load(opt.catalog), json.loads((HERE / "weights.json").read_text()))
