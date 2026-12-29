"""Necessary time inequalities for the joint-seam proof. No spectra used here."""

from fractions import Fraction as Q
from pathlib import Path
from math import factorial
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "ratios"))
from check import SCALE, exponential  # noqa: E402

X = Q("4.12")
BUDGET = Q(".016")
SHIFT = Q(9, 4)
AVERAGE = Q(".003")
COST = {
    "time9": Q(2, 1125),
    "common": Q(".004"),
    "separate": Q(".00415"),
    "ideal": Q(".004855"),
    "rate9": Q(3, 800),
    "free": Q(57, 5000),
}


def need(ok, *message):
    if not ok:
        raise ArithmeticError(message)


def lo(x):
    x = Q(x)
    if x <= 0:
        return Q(exponential(-x)[0], SCALE)
    return Q(SCALE, exponential(x)[1])


def hi(x):
    return 1 / lo(-x)


def check():
    need(2 * SCALE < factorial(65) * 16**65, "exp remainder")
    for n in (6, 9):
        need(lo(Q(4 * (n - 1), n)) > 1 + 4 * (n - 1), "lines")
    need(COST["time9"] * 9 == BUDGET, "minimum time")
    # The rate-only conditions of BUDGET.md use neither X nor BUDGET.
    cap = Q(27, 800)
    need(hi(-100 * cap) < lo(cap) - 1, "absolute budget")
    need(COST["rate9"] * 9 == cap, "late")
    w = Q(13, 4)
    need(lo(w * 3 / 4) > 1 + 3 * w and hi(w) < 27, "Gram split")
    need(hi(SHIFT * cap / COST["free"] - 100 * cap) < 27, "arbitrary times")
    upper = BUDGET / COST["ideal"]
    direct = 27 * lo(X - SHIFT * max(upper, Q(16, 9)))
    need(direct > 1, "direct")
    print("direct multiplier floor x1e12", direct * 10**12 // 1)
    print(
        "case slope C pivot early_floor pivot_floor derivative_lo derivative_hi tangent_floor (x1e12)"
    )
    for name, C, pivot in [
        ("common", 45, Q("3.668")),
        ("separate", 36, Q("3.553")),
    ]:
        a = X * COST[name] / BUDGET
        b = a + AVERAGE
        # Warm region: the three lines or the 27-line bound on B itself.
        need(0 < a < b < SHIFT and BUDGET / COST[name] <= 4, "domain")
        warm = min(
            3 * lo((a - SHIFT) * Q(4, 5)),
            27 * lo(a * Q(4, 5) - 4),
            27 * lo((a - SHIFT) * Q(8, 3)),
        )
        # Convex lower envelope on [8/3,4], supporting line at a rational pivot.
        terms = [b * pivot, a * pivot, (b - SHIFT) * pivot]
        x, y, z = terms
        value = lo(x) - hi(y) + C * lo(z)
        left = b * lo(x) - a * hi(y) + C * (b - SHIFT) * hi(z)
        right = b * hi(x) - a * lo(y) + C * (b - SHIFT) * lo(z)
        line = value + min(left * (4 - pivot), right * (Q(8, 3) - pivot))
        need(Q(8, 3) < pivot < 4 and left <= right and min(warm, line) > 1, name)
        print(
            name,
            a,
            C,
            pivot,
            *[int(t * 10**12 // 1) for t in (warm, value, left)],
            int(-(-right * 10**12 // 1)),
            int(line * 10**12 // 1),
        )


if __name__ == "__main__":
    check()
