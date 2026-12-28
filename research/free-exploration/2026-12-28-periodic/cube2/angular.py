"""Certify the same frequency ratios by checking two cubic polynomials, without a frequency grid."""

from fractions import Fraction as Q
from pathlib import Path
import csv

from cycles import lp

BASE = Path(__file__).resolve().parent


def need(v, *arg):
    if not v:
        raise ArithmeticError(arg)


def cubic(f, left, right, level=0):
    # Exact cubic Bernstein coefficients at the two ends and from their derivatives.
    h = right - left
    a, b, c, d = [f(left + h * i / 3) for i in range(4)]
    x = (18 * b - 9 * c - 5 * a + 2 * d) / 6
    y = (18 * c - 9 * b - 5 * d + 2 * a) / 6
    need(f((left + right) / 2) * 8 == a + 3 * x + 3 * y + d, "degree")
    if min(a, x, y, d) >= 0:
        return 1
    need(min(a, d) >= 0 and level < 32, "uncertified", left, right)
    m = (left + right) / 2
    return cubic(f, left, m, level + 1) + cubic(f, m, right, level + 1)


def audit():
    _, _, lower = lp()
    prior = Q(lower * 10**12 // 1, 10**12)
    lines = (BASE / "response.txt").read_text().splitlines()
    p, b, w, s, v, fisher = map(Q, lines[1].split())
    with (BASE / "bounds.csv").open() as stream:
        upper = {Q(c["lambda"]): Q(c["upper"]) for c in csv.DictReader(stream)}
    need(p == prior and upper[1] == b and s > 1 and upper[s] <= prior + (s - 1) * w, "pressure")
    need(v == Q(5, 2) * (w - p) and fisher >= 16 * (w - p), "variance")
    print("k low_subintervals high_subintervals certified_angle")
    for case, line in zip([3, 6, 8, 15], lines[3:], strict=True):
        k, scalar, cap, _, theta, *_ = map(int, line.split())
        c = Q(347, 1500) if k == 3 else Q(1, 6)
        var = 4 * v / (3 * k)
        B = 2 + 2 * var
        m = Q(cap, 10**8)
        R = Q(10**8 - theta, 10**8 + theta)
        need(k == case and 1 < m < 2 and m * c < 1 and 0 < R < Q(3, 4), "input")
        need(m >= 1 + w if k == 3 else (m - 1) ** 2 * (1 + var) >= var, "mass")
        need(Q(scalar, 10**8) * k * c * (1 + var - c) >= var + c - c * c, "one channel")
        z = 1 / (m * m + 2 * m / c)

        def low(x):
            # x is the smaller eigenchannel's zeroth moment, which need not be <1.
            y = 2 - x
            pole = (B - c) * x - 1
            return c * x * x * pole - R * (y * pole - x * (1 - c * y) ** 2)

        def high(t):
            return c * (t - c) + (z - R * ((B - t) ** 2 + z)) * (m * (t - c) - (1 - c * m) ** 2)

        need((B - c) * (2 - m) > 1 and B * m >= 2, "poles")
        print(k, cubic(low, 2 - m, m), cubic(high, 1 / m, B - 1 / m), Q(theta, 10**8))


if __name__ == "__main__":
    audit()
