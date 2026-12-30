"""Check all u in (0,T], T<=6 after moving the vacuum baseline.
Inputs are two lower supports proved in THRESHOLD.md and the new
upper limit on the last-column trial space.
"""

from fractions import Fraction as F


def demand(ok, why):
    if not ok:
        raise ArithmeticError(why)


def exp_low(x):
    # x <= 0, bound exp(-x) above before inversion.
    demand(-9 <= x <= 0, "exponent")
    z = F(1)
    total = F(1)
    for k in range(1, 101):
        z *= (-x) / k
        total += z
    return 1 / (total + z * (-x) / 101 / (1 - (-x) / 102))


U = F("4.472633")
delta = U - F("4.472518")
rate = U - F("3.9611")


def lower(c):
    r = F(".00012")
    demand(delta * F("1.0145") < r and 0 < c < F(9, 4), "changes")

    def line(u):
        return F(".0145") - F(".0045") * (u - F("2.98")) - r * u

    def flat(u):
        return F(".014") - r * u

    demand(c * line(F("3.1")) > F(".0045") + r and c * flat(6) > r, "derivatives")
    return [
        12 * exp_low(-4 - 6 * c),
        12 * exp_low(-F(27, 4) - 3 * c),
        line(3) * exp_low(-3 * c),
        flat(F("3.1")) * exp_low(-F("2.9") * c),
    ]


if __name__ == "__main__":
    for c in (rate, F(".5145")):
        rows = lower(c)
        demand(min(rows) > F(".003"), "positive obstruction")
        print("rate", c, "four floors x1e12", *[v * 10**12 // 1 for v in rows])
