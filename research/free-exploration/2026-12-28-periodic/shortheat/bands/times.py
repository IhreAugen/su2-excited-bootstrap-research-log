"""Two evaluations of the width-44 low-spectrum envelope at time 5 and later."""

from math import ceil
from fractions import Fraction as Q
from collections import Counter
from itertools import product
from table import job, deleted
from lift_heat import upper
from sector_heat import need, SHIFT, census, shifts
from cross_sector_heat import shifts as recover, rank, arb


def profile(j, plus):
    targets = [job(i)[0] for i in range(1, 18)]
    m = {(s, c, k): Q(t, 100000) for s, c, k, t, r in targets}
    count = Counter()
    multiplicity = {3: 36, 7: 18, 5: 18, 6: 18}
    ranks = [1] + [sum(multiplicity[k] for k in deleted(i)) for i in (18, 19)] + [90]
    need(ranks == [1, 54, 72, 90])
    for k, i in enumerate((20, 18, 19)):
        count[Q(job(i)[0][3], 100000)] += ranks[k + 1] - ranks[k]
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
    b, *r = [job(i)[0][3] for i in range(1, 18)]
    modes = [
        [0, 3, 3, 3, 3, 6, 6, 6, 6],
        [1, 1, 4, 4, 4, 4, 4, 7, 7],
        [2, 2, 2, 2, 5, 5, 5, 5, 8],
    ]
    heads = (
        [job(20)[0][3]] * 53
        + [job(18)[0][3]] * 18
        + [job(19)[0][3]] * 18
        + [r[11]] * 12
    )
    floor = min(b, r[12], r[14])
    if not plus:
        heads += [r[i] for i in modes[j]] + [r[9]] * 36
        floor = min(floor, r[10], r[13], r[15])
    z = (-arb(floor) * (t - 5) / 100000).exp()
    vals = [(-arb(i) / 100000).exp() for i in heads if i < floor]
    return (-d * t).exp() * (138 * z + sum(y**t - z * y**5 for y in vals))


def components(j, h, b, t, up):
    # Split the estimator, not the physical trace, into its explicit terms
    # and the remaining accounting budget.
    from sector_heat import decay

    f = decay(SHIFT[j] * t, up)
    explicit = f * sum(n * decay(t * m, up) for m, n in h.items())
    left = 138 - sum(n * decay(5 * m, not up) for m, n in h.items())
    return explicit, f * left * decay((t - 5) * b, up)


def diagnosis(d):
    from sector_heat import decay
    from math import floor

    million = 10**6
    x = Q("4.168298720465")
    print("j plus T explicit ceil x1e6 reserve ceil x1e6 total ceil x1e6")
    for plus in (False, True):
        goal = Q(".003") if plus else Q(".020")
        for j in range(3):
            h, b = profile(j, plus)
            for t in (Q(5), Q(11, 2), Q(6)):
                a, r = components(j, h, b, t, True)
                need(a + r == upper(t, j, h, b, True, 5, 138), "split")
                v = alternate(j, plus, arb(t.numerator) / t.denominator, d[j])
                lo = upper(t, j, h, b, False, 5, 138)
                need(
                    arb(lo.numerator) / lo.denominator
                    <= v
                    <= arb((a + r).numerator) / (a + r).denominator,
                    "time check",
                )
                print(
                    j,
                    int(plus),
                    t,
                    ceil(a * million),
                    ceil(r * million),
                    ceil((a + r) * million),
                )
            cutoff = next(
                t for t in range(6, 40) if components(j, h, b, t, True)[0] < goal
            )
            need(
                components(j, h, b, cutoff - 1, False)[0] > goal,
                "previous explicit sum",
            )
            print("explicit alone", j, int(plus), "first integer", cutoff)
    h, b = profile(2, True)
    need(h[min(h)] == 53)
    # One neutral term alone violates the early step even with zero pressure cost.
    ratio = Q(3, 2) * decay(6 * (min(h) + SHIFT[2]), False) / decay(x, True)
    need(ratio > 1)
    print("early ratio for one term, floor x1e6", floor(ratio * million))
    for n in (53, sum(h.values())):
        # If n positive-sector contributions are all charged the same
        # shift, this is the break-even shift with no other expenditure.
        for t in (5, 6):
            f = (arb(n * 1000) / 3).log() / t
            k = int((f * million).floor().unique_fmpz())
            need(
                n * decay(Q(t * k, million), False)
                > Q(".003")
                > n * decay(Q(t * (k + 1), million), True),
                "uniform shift",
            )
            print("equal-cost threshold", n, t, "floor x1e6", k)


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
                i for i in range(11, 120) if upper(i, j, h, b, True, 5, 138) < goal
            )
            goal2 = arb(goal.numerator) / goal.denominator
            for y in [t - 1, t]:
                w = alternate(j, plus, y, d[j])
                need((w < goal2 if y == t else w > goal2), "threshold")
                lo = upper(y, j, h, b, False, 5, 138)
                hi = upper(y, j, h, b, True, 5, 138)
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
                *(ceil(upper(i, j, h, b, True, 5, 138) * 10**12) for i in (t - 1, t)),
                w.str(15),
            )

    diagnosis(d)


if __name__ == "__main__":
    main()
