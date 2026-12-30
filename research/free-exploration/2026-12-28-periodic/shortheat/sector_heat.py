"""Convert sector-by-sector min-max floors to rigorous heat bounds.
The rank estimate uses a single auxiliary budget at 18, also for the positive sector.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil
import sys
from sector_rows import HERE, DEN, TESTS, ORIGIN, need

sys.path[:0] = [str(HERE.parent / d) for d in ("ratios", "eighth")]
from check import exponential, SCALE
from moments8 import inputs
from functools import cache

SHIFT = [Q(k, 10**6) for k in [2518, 1403, 302]]
FLOOR = {(s, cut, n): Q(m, DEN) for s, cut, n, m, _ in TESTS}


def shifts():
    v = (10000, 9998, 9996, 9988, 9989, 10042, 9914, 9347, 7730)
    for j, d in enumerate(SHIFT):
        _, N, H, W = inputs(8, j)[0]

        def quad(A):
            return sum(
                x * y * A[k, i] for k, x in enumerate(v) for i, y in enumerate(v)
            )

        need(
            quad(N) > 0 and quad(W) - quad(H) > (ORIGIN + d) * quad(N),
            "true ground shift",
        )


def census():
    found = Counter()
    for row in (HERE.parent / "filters/census.txt").read_text().splitlines():
        s, q, j, n, dim = map(int, row.split())
        if q <= 12:
            need(n == dim, "low multiplicity")
            found[s, q] += dim
    need(found == {(0, 12): 90, (1, 6): 9, (1, 12): 36, (2, 9): 12}, "low census")


def caps(seams, plus):
    def modes(b):
        return [1, 1, 4] if b else [0, 3, 3]

    labels = sorted(a + b for a, b in product(modes(seams >= 1), modes(seams == 2)))
    heads = Counter({FLOOR[0, 0, -1]: 90, FLOOR[2, 0, -1]: 12})
    rest = [FLOOR[0, 12, -1], FLOOR[2, 9, -1], FLOOR[6, 0, -1]]
    if not plus:
        heads.update(FLOOR[1, 0, t] for t in labels)
        heads[FLOOR[1, 6, -1]] += 36
        rest += [FLOOR[1, 12, -1], FLOOR[3, 0, -1], FLOOR[7, 0, -1]]
    need(max(heads) < min(rest), "threshold")
    return heads, min(rest)


@cache
def decay(x, upper):
    return Q(exponential(x)[int(upper)], SCALE)


def bound(t, j, plus, upper):
    need(t >= 18, "time")
    heads, b = caps(j, plus)
    a = sum(n * decay(g * t, upper) for g, n in heads.items())
    reserve = 639 - sum(n * decay(g * 18, not upper) for g, n in heads.items())
    need(reserve > 0, "auxiliary")
    return (a + reserve * decay(b * (t - 18), upper)) * decay(SHIFT[j] * t, upper)


def main():
    shifts()
    census()
    print(
        "j positive-only count floor_x1e6 rest_floor_x1e6 first_time previous current (ceil x1e12)"
    )
    for plus, goal, stop in [(False, Q(".020"), 98), (True, Q(".003"), 107)]:
        times = []
        for j in range(3):
            heads, b = caps(j, plus)
            first = next(
                t for t in range(19, stop + 1) if bound(t, j, plus, True) < goal
            )
            need(bound(first - 1, j, plus, False) > goal, "previous")
            times.append(first)
            print(
                j,
                int(plus),
                sum(heads.values()),
                int((min(heads) + SHIFT[j]) * 10**6),
                int((b + SHIFT[j]) * 10**6),
                first,
                *(ceil(10**12 * bound(t, j, plus, True)) for t in [first - 1, first]),
            )
        need(max(times) == stop, "latest threshold")
        print("common times and upper caps x1e12")
        for t in [50, 90, 98, 107]:
            print(t, *(ceil(10**12 * bound(t, j, plus, True)) for j in range(3)))
    print("PASS shifted gaps and two thermal budgets; 18 is an auxiliary time")


if __name__ == "__main__":
    main()
