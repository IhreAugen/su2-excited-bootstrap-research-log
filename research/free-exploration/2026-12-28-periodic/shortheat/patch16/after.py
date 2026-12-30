"""Check propagation for both finite enclosures and the centre-sign control."""

from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import sys

Z = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(Z), str(Z / "colours")]
from colours.propagate import (
    actual,
    ctx,
    need,
    rank,
    shifts,
    SHIFT,
    alternate,
    profile,
    recover,
)


def run():
    ctx.prec = 448
    rank()
    shifts()
    for j, d in enumerate(recover()):
        need(SHIFT[j] * 10**6 == int((d * 10**6).unique_fmpz()), "shift")
    for label, a, b in (
        ("samples", 63306, 45901),
        ("replica", 63821, 46308),
        ("absolute", 63306, 51161),
    ):
        print(label, "j plus T Vx1000 upper head remainder x1e6")
        for plus in (False, True):
            if label == "absolute" and not plus:
                continue
            for j in range(3):
                if label != "samples" and j != 2:
                    continue
                h, c = profile(j, plus)
                need((h, c) == alternate(j, plus), "counts")
                goal = Q(".003" if plus else ".020")
                v = b if plus else a

                def value(t):
                    return actual(t, h, c, Q(21, 5), Q(v, 1000), j)

                t0 = next(t for t in range(6, 30) if value(t)[0] < goal)
                need(value(t0 - 1)[2] > goal, "previous")
                for t in (
                    (5, Q(11, 2), 6, t0 - 1, t0) if label == "samples" else (t0 - 1, t0)
                ):
                    s, u, _lower, p, r = value(t)
                    print(j, int(plus), t, v, *(ceil(10**6 * x) for x in (s, p, r)))
    print("PASS flux-resolved propagation")


if __name__ == "__main__":
    run()
