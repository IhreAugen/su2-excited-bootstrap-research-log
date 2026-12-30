"""Propagate the positive and full budgets separately, at the same physical times."""

from pathlib import Path
from fractions import Fraction as Q
from math import ceil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "coupled"))
from budget import alternate, profile, need
from sector_heat import shifts, SHIFT, decay
from lift_heat import upper
from cross_sector_heat import rank, shifts as recover, arb, ctx
from sums import POINTS


def actual(t, heads, c, u, V, j):
    def price(x):
        return (-arb(x.numerator) / x.denominator).exp()

    s = price(SHIFT[j] * t)
    low = sum(n * decay(m * t, True) for m, n in heads.items()) * decay(
        SHIFT[j] * t, True
    )
    rest = (V - sum(n * decay(m * u, False) for m, n in heads.items())) * decay(
        c * (t - u) + SHIFT[j] * t, True
    )
    g = sum(n * price(m * u) * (price((m - c) * (t - u)) - 1) for m, n in heads.items())
    y = s * price(c * (t - u)) * (arb(V.numerator) / V.denominator + g)
    a = upper(t, j, heads, c, False, u, V)
    b = upper(t, j, heads, c, True, u, V)
    need(
        y >= a.numerator / arb(a.denominator) and y <= b.numerator / arb(b.denominator),
        "enclosure",
    )
    return b, u, a, low, rest


def main():
    ctx.prec = 448
    shifts()
    rank()
    d = list(recover())
    print("j plus T u upper head tail. Rounding each up to units of 1e-6")
    for j in range(3):
        need(SHIFT[j] * 10**6 == int((d[j] * 10**6).unique_fmpz()), "shift")
        for plus in (False, True):
            heads, c = profile(j, plus)
            need((heads, c) == alternate(j, plus), "counts")
            goal = Q(".003" if plus else ".020")

            def test(t):
                return [
                    actual(t, heads, c, Q(k, 10), Q(b if plus else a, 100), j)
                    for k, x, a, b in POINTS
                    if 10 * t >= k
                ]

            def show(t):
                v, u, a, h, r = min(test(t))
                print(j, int(plus), t, u, *(ceil(z * 10**6) for z in (v, h, r)))

            for t in (5, Q(11, 2), 6):
                show(t)
            T = next(t for t in range(7, 30) if min(test(t))[0] < goal)
            need(all(v[2] > goal for v in test(T - 1)), "previous")
            show(T - 1)
            show(T)
    print("PASS rational and Arb propagation with flux resolution")


if __name__ == "__main__":
    main()
