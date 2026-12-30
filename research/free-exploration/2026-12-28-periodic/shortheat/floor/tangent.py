"""Evaluate a fixed supporting functional with rational exponential bounds."""

from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import sys
from collections import defaultdict

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "characters"))
from axes import SHIFT, COSTS, CUTOFF, demand, expo

L = [lo + (Q(3, 100) - SHIFT[0]) * Q(4, 9) for lo, hi in COSTS]
RHO = Q(3, 2) * (L[0] - Q(3, 2))
RATE = CUTOFF + SHIFT[0]
GRID = 10**12
PARAMS = [
    list(map(Q, row.split()))
    for row in (
        "1.003 .165 1.009 .992 .130",
        "1.005 .200 1.015 .986 .170",
        "1.007 .220 1.018 .984 .180",
    )
]


def mixture(row):
    x, s, a, b, t = row
    demand(x >= s > 0 and min(a, b) > 2 * t > 0, "support")
    terms = defaultdict(Q)
    terms[0] = -1 - (x**3 + s**3) / 2
    for i, r in enumerate((a, b)):
        weight = 3 * (x + (-1) ** i * s) / 4
        terms[0] -= weight * (r**3 / 2 + 3 * t**3 / 4)
        for k, m in enumerate((1, 2, 1)):
            terms[L[i + k]] += weight * Q(3, 8) * (m * r + Q(3, 2) * t * (1 - k))
        if i == 0:
            terms[RHO] += 3 * weight
    demand(len(terms) == 6 and all(v > 0 for k, v in terms.items() if k), "convex")
    return terms


def interval(terms, u, d):
    pairs = [(r, v * r**d) for r, v in terms.items()]

    def endpoint(high):
        return sum(c * expo(Q(r) * u, high == (c > 0)) for r, c in pairs)

    return Q(endpoint(False) * GRID // 1, GRID), Q(ceil(endpoint(True) * GRID), GRID)


def main():
    print("shifted exponents", *map(str, L), "extra", RHO)
    for i, p in enumerate(PARAMS):
        terms = mixture(p)
        print(
            "row",
            i + 1,
            "constant then weights in order",
            terms[0],
            *(str(terms[r]) for r in L + [RHO]),
        )
        for u in map(Q, ["3.101", "4", "5", "5.5", "6"]):
            y = interval(terms, u, 0)
            v = interval(terms, u, 1)
            print(
                "at", str(u), "value and slope x1e12", *(int(q * GRID) for q in y + v)
            )
            if i == 0 and u == Q("3.101"):
                demand(
                    0 < v[0] <= v[1] and y[0] - (u - Q(8, 3)) * v[1] > Q(".01504"),
                    "tangent",
                )
            if i == 0 and u == 4:
                demand(v[0] > 0 and y[0] > Q(".018"), "full")
            if i == 1 and u == 5:
                demand(v[0] > 0 and y[0] > Q(".02532"), "late")
    for n in (4, 6, 9):
        demand(expo(4 * Q(n - 1, n), False) > 1 + 4 * (n - 1), "winding")
    for c in (RATE, Q("0.531")):
        u = Q("2.97")
        v = [
            12 * expo(-4 - 6 * c, False),
            12 * expo(-Q(9, 4) * u - (6 - u) * c, False),
            Q(".015") * expo(-(6 - u) * c, False),
        ]
        print("rate", c, "three lower bounds x1e12", *(x * GRID // 1 for x in v))
        demand(min(v) > Q(".003185" if c == RATE else ".0030015"), "propagation")
    T = Q("5.12")
    p = Q(3, 2)
    r = Q(".370218")
    u = Q("2.97")
    plus = Q(".015") * expo(-(T - u) * RATE, False)
    full = min(9 * expo(-4 - r * T, False), Q(".018") * expo(-(T - 4) * r, False))
    demand(
        12 * expo(-Q(9, 4) * u, False) > Q(".015")
        and 9 * expo(Q(-6), False) > Q(".018"),
        "split",
    )
    demand(expo(-r * T, False) > Q(".018"), "slot")
    demand(expo(-Q(8, 3) * r, False) > 9 * expo(Q(-4), True), "earlier slot")
    demand(
        12 * expo(-4 - T * RATE, False) > plus
        and 0 < r < Q(3, 2)
        and 0 < RATE < Q(9, 4),
        "monotonicity",
    )
    a, d = Q(".0218"), Q(".00957")
    demand(
        full + 5 * Q(".003") / p > a and plus + 5 * Q(".0055") / (4 * p) > d,
        "first lift",
    )
    demand(a < 2 * d + 1 and a > d and Q(".11") ** 2 < a - d, "order")
    low = p * d + (a - d) * Q(".11")
    goal = expo(-Q("4.168298720465"), True)
    demand(low > goal and T * Q(".003") == Q(".01536"), "early and late")
    print(
        "x1e12 full plus early lower and target upper",
        *(x * GRID // 1 for x in [full, plus, low]),
        ceil(goal * GRID),
    )
    print("PASS supporting mixtures and entire anchor interval")


if __name__ == "__main__":
    main()
