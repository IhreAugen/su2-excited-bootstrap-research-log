"""Check dominance on every original row, without colour refinement or rounding."""

from fractions import Fraction as Q
from functools import cache
from math import lcm
from pathlib import Path
import argparse
import json

from basis import check
from combine import Catalog, FACTOR

SOURCE = Path(__file__).resolve().parent / "weights.json"


def audit(book, witness=SOURCE):
    proof = json.loads(witness.read_text())
    for (r, wt, wn), R in zip(proof, (Q(2, 5), Q(57, 100)), strict=True):
        check(Q(r) == R, "endpoint")
        q = Q(797, 12500)
        k = 1 - 4 * R / 3
        cost = 72 * q * R
        for s, floor4 in enumerate((24, 22, 21, 21, 21, 21, 24, 24)):
            w = wn if s == 7 else wt
            check(len(w) == len(book.labels), "weights")
            sector = s if s < 7 else 0
            a = Q((62, 62, 81, 76, 81, 76, 62, 75)[s], 1000)
            if s == 7:
                t = Q(29, 25) - 2 * R
                b = cost + Q(3, 20) - 6 * (k - t)
            else:
                t = Q(0)
                b = cost + Q(1, 20) - Q(21, 4) * k
            tab = {0: -R}
            for h in range(floor4, 85):
                e = Q(h, 4)
                E = (1 - t) * e + b
                D = E - (1 - k) * e - cost
                check(D > 0, "high energy")
                # Expand the polynomial in the graph parameter a before comparing.
                tab[3 * h] = (-(R**2) + 2 * a * R * (E - D) + a * a * E * (D - E)) / D
                tab[3 * h + 1] = (-a * R**2 + a * a * R * (E - D / 2)) / D
                tab[3 * h + 2] = -a * a * R**2 / D
            scale = lcm(4, b.denominator, 4 * t.denominator, *(x.denominator for x in tab.values()))
            coeff = {i: int(x * scale) for i, x in tab.items()}

            @cache
            def dot(code):
                return sum(z * coeff[j] for j, z in book.patterns[code])

            v = {}
            for i, (label, h, u) in enumerate(book.labels):
                if label != sector:
                    continue
                check(type(w[i]) is int and w[i] > 0, "nonpositive witness")
                v[i] = int((Q(h, 4) * (1 - t) + b) * scale) * u * FACTOR * w[i]
            for i, j, code in book.pairs:
                if i not in v:
                    continue
                r0 = dot(code)
                if i == j:
                    v[i] += r0 * w[i]
                else:
                    v[i] -= abs(r0) * w[j]
                    v[j] -= abs(r0) * w[i]
            check(v and min(v.values()) > 0, "unfolded margin")
            print(R, s, len(v), min(v[i] * 10**10 // (w[i] * FACTOR * scale) for i in v))
    print("PASS")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("catalog", type=Path)
    args = ap.parse_args()
    audit(Catalog.load(args.catalog))
