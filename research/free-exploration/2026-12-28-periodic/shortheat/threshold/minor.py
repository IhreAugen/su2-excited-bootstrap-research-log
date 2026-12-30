"""A rational supporting functional for the joint two-lift majorant.
All energy inputs are lower endpoints. No optimization in the checks.
"""

from fractions import Fraction as Q
from math import ceil
from collections import defaultdict
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "floor"))
from tangent import L, RATE, interval, expo, demand, GRID

R = L[0] - Q(3, 2)


def support(p, par):
    a = par[:2]
    b = par[2:6]
    x, y, z = par[6:]
    demand(x >= y >= z > 0 and min(a) > max(b) > 0, "tangents")
    coef = defaultdict(Q)
    coef[0] = -1 - (x**3 + (1 + Q(p, 2)) * y**3 + z**3) / 2
    for k, w in enumerate((4 + Q(p, 2), 3 + Q(p, 4), 4, 2)):
        i, j = divmod(k, 2)
        f = Q(3, 2) * ((x - y) / 4 + (1 - i) * (y - z) / 2 + int(k == 0) * z)
        coef[0] -= f * (a[i] ** 3 + w * b[k] ** 3) / 2
        for d, n in enumerate((1, 2, 1)):
            coef[L[i + d]] += f * Q(3 * n, 8) * (a[i] - b[k])
        for d in range(1 + j):
            coef[L[i + d]] += f * Q(3, 2 * (1 + j)) * b[k]
        if not i:
            coef[R] += f * (6 - 3 * j) * b[k]
    demand(len(coef) == 6 and all(c > 0 for r, c in coef.items() if r), "convex")
    return coef


def propagated(T, c):
    # For u from 2.98 to 3.1 use (.0145 - .0045*(u-2.98)).
    demand(c > 0 and Q(".0045") < c * (Q(".0145") - Q(".0045") * Q(".12")), "increase")
    demand(
        c < Q(9, 4) and 12 * expo(-Q("2.98") * Q(9, 4), False) > Q(".0145"), "windings"
    )
    return min(
        12 * expo(-4 - c * T, False),
        Q(".0145") * expo(-c * (T - Q("2.98")), False),
        Q(".014") * expo(-c * (T - Q("3.1")), False),
    )


def main():
    demand(len(L) == 4 and all(L[i] > L[i + 1] for i in range(3)), "order")
    demand(L[0] + L[2] > 2 * L[1], "first convexity")
    demand(
        expo(6 * (L[0] - L[-1]), True) < Q("1.23")
        and 4 * expo(Q(-4), True) < Q(".074"),
        "order of slopes",
    )
    print("input exponents", *L, R, "rate", RATE)
    rows = {}
    for line in (HERE / "lines.txt").read_text().splitlines():
        u, p, *par = line.split()
        u, p = Q(u), int(p)
        c = support(p, [Q(int(t), 10**5) for t in par])
        lo, hi = interval(c, u, 0)
        a, b = interval(c, u, 1)
        print(
            "row", u, p, "value slope x1e12", *[int(t * GRID) for t in (lo, hi, a, b)]
        )
        rows[u, p] = lo, a, b
    r, a, b = rows[Q("2.98"), 1]
    demand(r > Q(".0145") and a > -Q(".0045"), "first line")
    r, a, b = rows[Q("3.28533"), 1]
    demand(r - 4 * max(abs(a), abs(b)) > Q(".014"), "global on [8/3,6]")
    r, a, b = rows[Q("4.1"), 0]
    demand(a > 0 and r > Q(".01745"), "complete")
    for t, u, v in [
        ("5", ".0225", ".02066"),
        ("5.5", ".02582", ".02370"),
        ("6", ".02940", ".02699"),
    ]:
        demand(rows[Q(t), 0][0] > Q(u) and rows[Q(t), 1][0] > Q(v), "direct")
    for c, limit in [(RATE, Q(".003094")), (Q(".52"), Q(".003015"))]:
        result = propagated(Q(6), c)
        demand(result > limit, "all starts")
        print("T6 plus", c, result * GRID // 1)
    T = Q("5.12")
    r = Q(".370218")
    demand(
        expo(-T * r, False) > Q(".01745")
        and expo(-r * Q(8, 3), False) > 9 * expo(Q(-4), True),
        "one slot",
    )
    demand(9 * expo(-Q("4.1") * Q(3, 2), False) > Q(".01745"), "short lines")
    full = min(
        9 * expo(-4 - r * T, False), Q(".01745") * expo(-r * (T - Q("4.1")), False)
    )
    plus = propagated(T, RATE)
    demand(full > Q(".0119") and plus > Q(".00485"), "early")
    a, d = Q(".0219"), Q(".00943")
    demand(full + Q(".01") > a and plus + 5 * Q(".0055") / 6 > d, "pressure")
    demand(Q(".111") ** 2 < a - d and a < 1 + 2 * d, "rectangle")
    low = Q(3, 2) * d + Q(".111") * (a - d)
    goal = expo(Q("-4.168298720465"), True)
    demand(low > goal and T * Q(".003") == Q(".01536"), "path")
    print("T5.12 full plus", full * GRID // 1, plus * GRID // 1)
    print("early lower and goal upper", low * GRID // 1, ceil(goal * GRID))
    print("PASS")


if __name__ == "__main__":
    main()
