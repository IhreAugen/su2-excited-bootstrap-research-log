"""Use a common set of trace anchors with the q<=44 floors.
Compare rational exponential enclosures with Arb on a different summation.
"""

from fractions import Fraction as Q
from pathlib import Path
from math import ceil
import sys
from flint import ctx, arb
from temperature import POINTS


def selection(profile, other=None):
    from sector_heat import need, SHIFT, shifts
    from lift_heat import upper
    from cross_sector_heat import shifts as recover

    ctx.prec = 448
    shifts()
    d = list(recover())
    anchors = {Q(k, 10): cap for k, x, y, cap in POINTS}
    anchors[6] = min(anchors[6], 102)

    def r(a):
        return arb(a.numerator) / a.denominator

    print("j plus T anchor upward x1e6")
    for plus in (False, True):
        for j in range(3):
            heads, c = profile(j, plus)
            if other is not None:
                need((heads, c) == other(j, plus), "ranks")
            need(SHIFT[j] * 10**6 == int((d[j] * 10**6).unique_fmpz()), "shifts")

            def test(t, u):
                V = anchors[u]
                high = upper(t, j, heads, c, True, u, V)
                low = upper(t, j, heads, c, False, u, V)
                aux = sum(
                    n * (-r(m * u)).exp() * ((r((c - m) * (t - u))).exp() - 1)
                    for m, n in heads.items()
                )
                val = (V + aux) * (-r(c * (t - u)) - r(t) * d[j]).exp()
                need(val >= r(low) and val <= r(high), "agreement", t, u)
                return high

            goal = Q(".003") if plus else Q(".020")

            def best(t):
                return min((test(t, u), u) for u in anchors if u <= t)

            def show(t):
                v, u = best(t)
                print(j, int(plus), t, u, ceil(10**6 * v), flush=True)

            for t in (Q(5), Q(11, 2), Q(6)):
                show(t)
            t = next(t for t in range(7, 55) if best(t)[0] < goal)
            need(
                all(
                    upper(t - 1, j, heads, c, False, u, V) > goal
                    for u, V in anchors.items()
                ),
                "previous",
            )
            show(t - 1)
            show(t)
    print("PASS five anchor comparisons")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bands"))
    from times import profile

    selection(profile)
