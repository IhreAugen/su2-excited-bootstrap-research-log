"""Separate head and residual costs. These describe the envelope, not the spectrum."""

from budget import alternate
from sector_heat import SHIFT, decay, need
from lift_heat import upper
from fractions import Fraction as F
from math import ceil


def cost(plus, t, u=F("4.2"), V=184):
    h, c = alternate(2, plus)
    d = SHIFT[2]
    goal = F(".003" if plus else ".020")

    def parts(up):
        def head(s):
            return sum(n * decay(s * x, up) for x, n in h.items())

        rem = V - sum(n * decay(u * x, not up) for x, n in h.items())
        need(rem > 0, "budget")
        return (
            decay(d * t, up) * head(t),
            decay(d * t, up) * rem * decay(c * (t - u), up),
        )

    lo, hi = parts(False), parts(True)
    need(
        sum(lo) == upper(t, 2, h, c, False, u, V)
        and sum(hi) == upper(t, 2, h, c, True, u, V),
        "split",
    )
    if hi[0] < goal:
        v = sum(n * decay(u * x, False) for x, n in h.items()) + (goal - hi[0]) / (
            decay(d * t, True) * decay(c * (t - u), True)
        )
        m = int(10**6 * v)
        need(upper(t, 2, h, c, True, u, F(m, 10**6)) <= goal, "inversion")
    else:
        need(lo[0] > goal, "head floor")
        m = "none"
    print(int(plus), t, *(ceil(x * 10**6) for x in hi), m)


if __name__ == "__main__":
    print("double seam. plus T head-up remainder-up sufficient V(4.2) x1e6")
    for plus in (False, True):
        for t in (5, 6, 20, 21, 22, 23):
            cost(plus, t)
