"""Test the effect of the improved budget alone on the six strip times."""

from pathlib import Path
import sys
from fractions import Fraction as F
from math import ceil
from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from strip_heat import profile
from strip_rows import plan
from lift_heat import upper
from sector_heat import need, shifts, census
from cross_sector_heat import shifts as recover, rank


def alternate(j, plus, t, d):
    m = [plan(i)[0][3] for i in range(18)]
    heads = [m[0]] * 90 + [m[13]] * 12
    b = min(m[1], m[14], m[16])
    if not plus:
        modes = (
            [0] + [3] * 4 + [6] * 4,
            [1] * 2 + [4] * 5 + [7] * 2,
            [2] * 4 + [5] * 4 + [8],
        )
        heads += [m[k + 2] for k in modes[j]] + [m[11]] * 36
        b = min(b, m[12], m[15], m[17])
    z = (-arb(b) * (t - 6) / 100000).exp()
    terms = [(-arb(i) / 100000).exp() for i in heads if i < b]
    return (-d * t).exp() * (129 * z + sum(a**t - z * a**6 for a in terms))


def main():
    ctx.prec = 448
    shifts()
    census()
    rank()
    d = list(recover())
    print("j plus T previous current (ceil x1e12) interval at threshold")
    for plus in (False, True):
        goal = F(".003" if plus else ".020")
        for j in range(3):
            heads, b = profile(j, plus)

            def bound(t, up):
                return upper(t, j, heads, b, up, 6, 129)

            t = next(t for t in range(6, 120) if bound(t, True) < goal)
            need(bound(t - 1, False) > goal, "transition")
            for a in (t - 1, t):
                check = alternate(j, plus, a, d[j])
                low, high = bound(a, False), bound(a, True)
                need(
                    arb(low.numerator) / low.denominator
                    <= check
                    <= arb(high.numerator) / high.denominator,
                    "bracket",
                )
            print(
                j,
                int(plus),
                t,
                *(ceil(10**12 * bound(i, True)) for i in (t - 1, t)),
                check.str(15),
            )


if __name__ == "__main__":
    main()
