"""Rational and Arb trace checks for the coupled C68 + A44 estimates."""

from table import Z, job, PROFIT, COUPLING, HEIGHT, need
from fractions import Fraction as F
import sys

sys.path.append(str(Z / "response"))
from response.anchors import selection
from bands.times import profile
from collections import Counter
from response.curvature import L, B


def alternate(j, plus):
    def floor(i):
        return F(job(i)[0][3], 100000)

    modes = (
        [0, 3, 3, 3, 3, 6, 6, 6, 6],
        [1, 1, 4, 4, 4, 4, 4, 7, 7],
        [2, 2, 2, 2, 5, 5, 5, 5, 8],
    )
    rows = [floor(20)] * 53 + [floor(18)] * 18 + [floor(19)] * 18 + [floor(13)] * 12
    rest = [floor(i) for i in (1, 14, 16)]
    if not plus:
        rows.extend(floor(t + 2) for t in modes[j])
        rows += [floor(11)] * 36
        rest.extend(floor(i) for i in (12, 15, 17))
    c = min(rest)
    low = Counter(x for x in rows if x < c)
    return low, c


def main():
    from cross_sector_heat import rank
    from sector_heat import SHIFT

    need(L == COUPLING and B == 54 * HEIGHT and len(PROFIT) == 6, "line")
    rank()
    print("j plus heads commonx1e5 gapx1e6")
    for j in range(3):
        for plus in (False, True):
            t, b = alternate(j, plus)
            print(
                j, int(plus), sum(t.values()), b * 100000, (min(t) + SHIFT[j]) * 10**6
            )
    selection(profile, alternate)


if __name__ == "__main__":
    main()
