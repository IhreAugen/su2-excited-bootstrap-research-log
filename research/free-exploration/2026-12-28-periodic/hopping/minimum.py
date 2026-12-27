"""Bounds for the first real minimum and positive crossing of the scaling function."""

from math import comb
from fractions import Fraction as F
from returns import load, check, multiply


def series(x, shift=None):
    """Enclose sum_{j>=0} a_{j+shift} x^j/j! for central-binomial squares, or the exponential."""
    n = 96
    c = 1 if shift is None else 16
    check(0 <= c * x < n + 2, x)
    out = F()
    power = F(1)
    for j in range(n + 1):
        out += power * (1 if shift is None else comb(2 * (j + shift), j + shift) ** 2)
        power *= x / (j + 1)
    term = power * (1 if shift is None else comb(2 * (n + 1 + shift), n + 1 + shift) ** 2)
    return out, out + term / (1 - c * x / (n + 2))


def ranges(a, b):
    beta, eta = load()
    h = 4 * beta[0] - eta[1], 4 * beta[1] - eta[0]

    def row(j):
        return series(a * beta[0], j)[0], series(b * beta[1], j)[1]

    s, t = row(0), row(1)
    den = series(a * h[0])[0], series(b * h[1])[1]
    r = multiply(beta, t)
    y = multiply(h, s)
    return (s[0] / den[1], s[1] / den[0]), (r[0] - y[1], r[1] - y[0])


def sign(x, minimum):
    s, t = ranges(x, x)
    a, b = t if minimum else (s[0] - 1, s[1] - 1)
    if a > 0:
        return 1
    if b < 0:
        return -1
    return 0


def bisect(minimum):
    unit = 10**5
    a = unit
    b = 120 * unit
    check(sign(F(a, unit), minimum) == -1 and sign(F(b, unit), minimum) == 1, "bracket")
    while b - a > 1:
        m = (a + b) // 2
        s = sign(F(m, unit), minimum)
        if s > 0:
            b = m
        elif s < 0:
            a = m
        else:
            if b - a <= 8:
                break
            if sign(F(m + 2, unit), minimum) == 1 and sign(F(m - 2, unit), minimum) == -1:
                a, b = m - 2, m + 2
                break
            raise ArithmeticError(("insufficient resolution", a, b))
    print("minimizer" if minimum else "crossing", "x times", unit, "in", a, b)
    if minimum:
        lo, hi = ranges(F(a, unit), F(b, unit))[0]
        print("value x 10^7 in", lo * 10**7 // 1, -(-hi * 10**7 // 1))


if __name__ == "__main__":
    bisect(True)
    bisect(False)
