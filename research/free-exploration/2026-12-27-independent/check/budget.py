"""Exact checks after freezing the wave coefficients. No old solver or ledger input."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil, isqrt
import json
import sys
from lattice import guard
from solve import load_problems


def budget(jobs, waves):
    cases = load_problems(jobs)
    total = Counter()
    seen = set()
    with open(waves) as data:
        for row in data:
            i, energy, blocks, costs = json.loads(row)
            guard(i not in seen, i)
            seen.add(i)
            for (shape, n, roots, belt, edges), upper in zip(cases[i][1], costs, strict=True):
                total[sum(n)] += Q(roots, len(shape)) * Q(upper)
    guard(seen == set(cases) and set(total) == set(range(1, 7)), "ledger coverage")
    return [Q(0)] + [total[i] for i in range(1, 7)]


def evaluate(coeff, r):
    a = [v * r**n for n, v in enumerate(coeff)]
    s = sum(a)
    tail = sum(x * y for i, x in enumerate(a) for j, y in enumerate(a) if i + j > 6)
    return s, tail, s * (1 - s) + tail


def limit(coeff, r):
    s, _, b = evaluate(coeff, r)
    return s < Q(1, 2) and b < Q(1, 4)


def floor_root(x, scale):
    y = isqrt(x.numerator * scale**2 // x.denominator)
    guard(Q(y, scale) ** 2 <= x < Q(y + 1, scale) ** 2, "sqrt direction")
    return Q(y, scale)


def thresholds(coeff):
    den = 10**12
    left, right = 0, den
    while right - left > 1:
        mid = (left + right) // 2
        if limit(coeff, Q(mid, den)):
            left = mid
        else:
            right = mid
    s, _, b = evaluate(coeff, Q(right, den))
    guard(s < Q(1, 2) and b > Q(1, 4) and limit(coeff, Q(left, den)), "threshold")
    print("last bracketing integers at scale", den, left, right)
    r = Q(2, 9)
    s, _, b = evaluate(coeff, r)
    gap = floor_root(9 * (1 - 4 * b), den)
    d = (1 - gap / 3) / 2
    guard(s < d < Q(1, 2) and d * (1 - d) >= b, ("tail root", d))
    print("gap at 2/9 rounded down", gap, "d", d)
    print("display floor", int(den * gap), "/", den)


def main():
    coeff = budget(*sys.argv[1:])
    display = coeff[:3] + [Q(ceil(x * 1000), 1000) for x in coeff[3:6]] + [Q(ceil(coeff[6] * 100), 100)]
    for i in range(1, 7):
        print(
            "A",
            i,
            "ledger",
            coeff[i],
            "decimal display only %.11f" % float(coeff[i]),
            "coarse",
            display[i],
        )
    for r, d in [
        (Q(1, 5), Q(370, 1000)),
        (Q(21, 100), Q(406, 1000)),
        (Q(11, 50), Q(460, 1000)),
        (Q(2, 9), Q(491, 1000)),
    ]:
        s, tail, b = evaluate(display, r)
        slack = (d - s) * (1 - d - s) - tail
        guard(s < d < Q(1, 2) and slack == d * (1 - d) - b > 0, (r, d, s, slack))
        print("test", r, "s", s, "d", d, "slack", slack, "gap", 3 * (1 - 2 * d))
    # Since a6 enters no product of total degree <=6, the full B increases linearly.
    margin = slack / r**6
    print("A6 room at last fixed d", margin, "decimal display only %.10f" % float(margin))
    for r in (Q(223, 1000), Q(1, 4)):
        for c in (display, coeff):
            s, _, b = evaluate(c, r)
            guard(not limit(c, r) and b > Q(1, 4), ("unexpected certificate", r))
            print("fails", r, "B > 1/4", "decimal display only %.10f" % float(b))
    print("coarse table")
    thresholds(display)
    print("rational ledger totals")
    thresholds(coeff)


if __name__ == "__main__":
    main()
