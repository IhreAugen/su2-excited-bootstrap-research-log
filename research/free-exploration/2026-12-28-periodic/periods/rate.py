"""Outward rational bounds for the area rate and finite Gaussian comparisons."""

from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path

UNIT = 10**19


def guard(ok, why):
    if not ok:
        raise ArithmeticError(why)


def sqrt_bounds(x):
    guard(x >= 0, "sqrt")
    m = isqrt(x.numerator * UNIT**2 // x.denominator)
    return F(m, UNIT), F(m + 1, UNIT)


def exp_minus(x, n=64):
    guard(0 <= x <= 1 and n % 2 == 0, "alternating")
    v = s = F(1)
    for j in range(1, n + 1):
        v *= -x / j
        s += v
    return s - v * x / (n + 1), s


def constants():
    def atan(d, n=24):
        y = F(1, d)
        lo = sum((-1) ** i * y ** (2 * i + 1) / (2 * i + 1) for i in range(n))
        return lo, lo + y ** (2 * n + 1) / (2 * n + 1)

    a, b = atan(5)
    c, d = atan(239)
    pi = (16 * a - 4 * d, 16 * b - 4 * c)
    n = 72
    lo = sum(
        sum(F((-1) ** k * comb(j, k), (2 * k + 1) ** 2) for k in range(j + 1)) / 2 ** (j + 1)
        for j in range(n)
    )
    G = (lo, lo + F(1, 2**n))
    return pi, G


def spanning_trees(L):
    # Fraction-free evaluation of one pinned Laplacian determinant.
    n = L * L - 1
    a = [[0] * n for _ in range(n)]
    for i in range(n + 1):
        x, y = divmod(i, L)
        for j in (x * L + (y + 1) % L, ((x + 1) % L) * L + y):
            if i < n:
                a[i][i] += 1
            if j < n:
                a[j][j] += 1
            if max(i, j) < n:
                a[i][j] -= 1
                a[j][i] -= 1
    last = 1
    for j in range(n - 1):
        pivot = a[j][j]
        guard(pivot > 0, "pivot")
        for i in range(j + 1, n):
            for k in range(j + 1, n):
                num = pivot * a[i][k] - a[i][j] * a[j][k]
                v, r = divmod(num, last)
                guard(not r, "Bareiss")
                a[i][k] = v
        last = pivot
    return a[-1][-1]


def print_range(label, a, b):
    guard(a <= b, "interval")
    k = 10**15
    print(label, "times 10^15", int(k * a), -((-k * b) // 1))


def main():
    (p, q), (g, h) = constants()
    root = sqrt_bounds(F(2))
    u, v = exp_minus(2 * h / p)[0], exp_minus(2 * g / q)[1]
    a, b = exp_minus(F(1, 2))
    print_range("pi", p, q)
    print_range("Catalan", g, h)
    print_range("Gaussian lower", p * a * u / (3 * root[1]), q * b * v / (3 * root[0]))
    print_range("geometric upper", root[0] * u / 3, root[1] * v / 3)
    for L in range(2, 9):
        m = L**2
        r = F(m - 1, 2 * m)
        tau = spanning_trees(L)
        # Square the bounds, avoiding an irrational square root.
        D = (4**m * m) ** 2 * tau
        low = (p * a * F(4, 3)) ** (2 * (m - 1)) * r ** (m - 1) / D
        high = (F(8, 3)) ** (2 * (m - 1)) * r ** (m - 1) / D
        print("L", L, "trees", tau)
        if L <= 5:
            line = (Path(__file__).with_name("sheet.txt")).read_text().splitlines()[L - 1]
            aa, c = line.split()[0:3:2]
            guard(int(aa) == L and low <= F(c) ** 2 <= high, "Gaussian and BL")
        if L == 6:
            y = 10**36
            print("L=6 sheet C_6 times 10^36", isqrt(int(y * y * low)), 1 + isqrt(int(y * y * high)))


if __name__ == "__main__":
    main()
