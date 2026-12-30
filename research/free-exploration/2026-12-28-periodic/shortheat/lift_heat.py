"""New low spectrum with the *same* shifted energy budget as PHASE.md.
Skip head entries stronger than the common residual floor. --alternate checks
the threshold via an independent list of low multiplicities and Arb powers.
"""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil
from lift_rows import specs, FLOORS, DEN
from sector_heat import decay, SHIFT, shifts, census, need


def profile(width, j, plus):
    f = {(s, q, k): Q(m, DEN) for s, q, k, m, _ in specs(width)}
    heads = Counter({f[0, 0, -1]: 90, f[2, 0, -1]: 12})
    rest = [f[0, 12, -1], f[2, 9, -1], f[6, 0, -1]]
    if not plus:

        def spectrum(on):
            return (1, 1, 4) if on else (0, 3, 3)

        for a, b in product(spectrum(j >= 1), spectrum(j >= 2)):
            heads[f[1, 0, a + b]] += 1
        heads[f[1, 6, -1]] += 36
        rest.extend([f[1, 12, -1], f[3, 0, -1], f[7, 0, -1]])
    b = min(rest)
    return {m: n for m, n in heads.items() if m < b}, b


def upper(t, j, heads, b, up, u=10, V=142):
    need(t >= u, "time")
    y = V - sum(n * decay(m * u, not up) for m, n in heads.items())
    need(y > 0, "budget")
    return decay(t * SHIFT[j], up) * (
        sum(n * decay(t * m, up) for m, n in heads.items()) + y * decay((t - u) * b, up)
    )


def rational(width):
    times = {}
    print("width j plus heads b_x1e5 gap_x1e6 time previous current (ceil x1e12)")
    for plus in (False, True):
        goal = Q(".003") if plus else Q(".020")
        for j in range(3):
            h, b = profile(width, j, plus)
            gap = (min(h) + SHIFT[j]) * 10**6
            t = next(i for i in range(11, 150) if upper(i, j, h, b, True) < goal)
            need(upper(t - 1, j, h, b, False) > goal, "previous")
            print(
                width,
                j,
                int(plus),
                sum(h.values()),
                b * DEN,
                gap,
                t,
                *(ceil(10**12 * upper(a, j, h, b, True)) for a in (t - 1, t)),
            )
            times[j, plus] = t
    return times


def alternate(width, times):
    from cross_sector_heat import shifts as recover, rank, arb

    rank()
    d = list(recover())
    modes = [
        [0] + [3] * 4 + [6] * 4,
        [1] * 2 + [4] * 5 + [7] * 2,
        [2] * 4 + [5] * 4 + [8],
    ]
    a, b, *rr = FLOORS[width]
    lines = rr[:9]
    x, y, long_axis, g, h, k, w = rr[9:]
    for (j, plus), t in times.items():
        vals = [a] * 90 + [long_axis] * 12
        rest = [b, g, k]
        if not plus:
            vals += [lines[n] for n in modes[j]] + [x] * 36
            rest += [y, h, w]
        threshold = min(rest)
        c = (-arb(threshold) / 10000).exp()
        caps = [(-arb(i) / 10000).exp() for i in vals if i < threshold]

        def check(t):
            p = arb(t) / 10
            z = c ** (p - 1)
            return (-d[j] * t).exp() * (142 * z + sum(y**p - y * z for y in caps))

        goal = arb(".003" if plus else ".020")
        before, now = check(t - 1), check(t)
        need(before > goal > now, "Arb threshold")
        print("Arb", width, j, int(plus), t, before.str(15), now.str(15))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--alternate", action="store_true")
    args = cli.parse_args()
    shifts()
    census()
    for width in FLOORS:
        times = rational(width)
        if args.alternate:
            alternate(width, times)


if __name__ == "__main__":
    main()
