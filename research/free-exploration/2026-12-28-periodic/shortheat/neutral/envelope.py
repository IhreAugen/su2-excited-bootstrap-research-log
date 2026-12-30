"""Sharp low-spectrum inputs and time-6 thermal envelope."""

from math import ceil
from fractions import Fraction as Q
from collections import Counter
from itertools import product
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "multiplet"))
from table import job, deleted
from lift_heat import upper
from sector_heat import need, SHIFT, census, shifts
from cross_sector_heat import shifts as recover, rank, arb


def profile(j, plus):
    targets = [job(i)[0] for i in range(18)]
    m = {(s, c, k): Q(t, 100000) for s, c, k, t, r in targets}
    count = Counter()
    ranks = (
        [1]
        + [sum({3: 36, 7: 18, 5: 18}[k] for k in deleted(i)) for i in (18, 19)]
        + [90]
    )
    need(ranks == [1, 54, 72, 90])
    for i, index in enumerate((0, 18, 19)):
        count[Q(job(index)[0][3], 100000)] += ranks[i + 1] - ranks[i]
    count[m[2, 0, -1]] += 12
    rest = [m[0, 12, -1], m[2, 9, -1], m[6, 0, -1]]
    if not plus:
        A = (0, 3, 3)
        B = (1, 1, 4)
        for u, v in product(B if j else A, B if j == 2 else A):
            count[m[1, 0, u + v]] += 1
        count[m[1, 6, -1]] += 36
        rest += [m[1, 12, -1], m[3, 0, -1], m[7, 0, -1]]
    b = min(rest)
    return {e: n for e, n in count.items() if e < b}, b


def alternate(j, plus, t, d):
    a, b, *r = [job(i)[0][3] for i in range(18)]
    modes = [
        [0, 3, 3, 3, 3, 6, 6, 6, 6],
        [1, 1, 4, 4, 4, 4, 4, 7, 7],
        [2, 2, 2, 2, 5, 5, 5, 5, 8],
    ]
    heads = [a] * 53 + [36020] * 18 + [37100] * 18 + [r[11]] * 12
    floor = min(b, r[12], r[14])
    if not plus:
        heads += [r[i] for i in modes[j]] + [r[9]] * 36
        floor = min(floor, r[10], r[13], r[15])
    z = (-arb(floor) * (t - 6) / 100000).exp()
    vals = [(-arb(i) / 100000).exp() for i in heads if i < floor]
    return (-d * t).exp() * (129 * z + sum(y**t - z * y**6 for y in vals))


def main():
    from flint import ctx

    # The rational enclosure uses a 10^86 scale.
    ctx.prec = 448
    shifts()
    census()
    rank()
    d = list(recover())
    print(
        "j plus heads b_x1e5 gap_x1e6 time previous current (ceil x1e12) interval at threshold"
    )
    for plus in [False, True]:
        goal = Q(".003") if plus else Q(".020")
        for j in range(3):
            h, b = profile(j, plus)
            t = next(
                i for i in range(11, 120) if upper(i, j, h, b, True, 6, 129) < goal
            )
            goal2 = arb(goal.numerator) / goal.denominator
            for y in [t - 1, t]:
                w = alternate(j, plus, y, d[j])
                need((w < goal2 if y == t else w > goal2), "threshold")
                lo = upper(y, j, h, b, False, 6, 129)
                hi = upper(y, j, h, b, True, 6, 129)
                need(
                    w >= arb(lo.numerator) / lo.denominator
                    and w <= arb(hi.numerator) / hi.denominator,
                    "same estimator",
                )
                need(hi < goal if y == t else lo > goal, "rational enclosure")
            print(
                j,
                int(plus),
                sum(h.values()),
                b * 100000,
                (min(h) + SHIFT[j]) * 10**6,
                t,
                *(ceil(upper(i, j, h, b, True, 6, 129) * 10**12) for i in (t - 1, t)),
                w.str(15),
            )


if __name__ == "__main__":
    main()
