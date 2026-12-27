"""Exact low-energy simultaneous projection and unprojected pressure budgets.

All bounds use the worst allowed r = 1 and the same denominator in the
charge estimate for every cubic L >= 4. No matrix eigenvalues are read.
"""

from fractions import Fraction as F
from math import ceil, isqrt

ALPHA = F(22, 15)
END = 16


def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def sqrt_up(x, places=27):
    s = 10**places
    k = isqrt(s * s * x.numerator // x.denominator)
    if F(k * k, s * s) < x:
        k += 1
    check((k - 1) ** 2 < x * s * s <= k * k, x)
    return F(k, s)


def barriers(mu):
    """r_n bounds X_n/X_(n-1) in the sense X_n <= r_n X_(n-1).
    y_n bounds X_n^2. The terminal 1 follows by the maximum principle.
    """
    check(0 <= mu <= 4, mu)
    ratios = {END + 1: F(1)}
    for n in range(END, 0, -1):
        pivot = ALPHA * n * (n + 2) / 4 - mu - 2 * ratios[n + 1]
        if pivot <= 0:
            break
        ratios[n] = 2 / pivot
    y = {min(ratios) - 1: F(1)}
    for n in range(min(ratios), END + 1):
        r2 = ratios[n] ** 2
        y[n] = r2 * min(y[n - 1], 1 / (1 + r2))
    # A direct geometric bound on all ratios after END (including END+1).
    slope = 2 / (ALPHA * (END + 1) * (END + 3) / 4 - mu - 2)
    check(0 < slope < 1, "slope")
    return ratios, y, slope


def loss(mu, L, K):
    _, y, t = barriers(mu)
    check(min(y) < K <= END, K)
    total = sum(y[n] for n in range(K, END + 1)) + y[END] * t * t / (1 - t * t)
    nlinks = 3 * L**3
    mass = nlinks * total
    check(mass < 1, (L, K, mu, "increase the cutoff"))
    error = 2 * nlinks * sqrt_up(y[K - 1] * y[K]) / (1 - mass)
    return mass, error


def density(K):
    """Reset all high-spin links to constants, without conditioning on success."""
    _, y, t = barriers(0)
    positive = sum(sqrt_up(y[n] * y[n - 1]) for n in range(K, END + 1))
    return 4 * (positive + y[END] * t / (1 - t * t))


def report():
    print("K = first omitted twice-spin. Upper bounds in units of 1e-15.")
    print("L K mu    lost norm squared   E_i(kept)-E_i, for 0 <= E_i-E_0 <= mu")
    for L in (4, 6, 12):
        for k in (7, 8, 9, 10):
            for m in (0, 1, 3, 4):
                p, err = loss(m, L, k)
                print(L, k, m, ceil(p * 10**15), ceil(err * 10**15))
    print("All cubic L >= 4. K   kinematic vacuum pressure cost per link (units 1e-15)")
    for k in range(5, 11):
        print(k, ceil(density(k) * 10**15))
    check(loss(1, 6, 8)[1] < F(5, 10**6) and loss(0, 6, 8)[1] < F(1, 10**6), "spectral comparison")
    check(density(8) < F(3, 10**9), "density budget")


if __name__ == "__main__":
    report()
