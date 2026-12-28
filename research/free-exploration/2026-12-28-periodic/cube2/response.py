"""Secants at unit coupling, Fisher information, and a frequency-uniform angle bound."""

from fractions import Fraction as Q
from math import isqrt, ceil
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
GRID = 10**8


def insist(test, tag):
    if not test:
        raise ValueError(tag)


def up(x):
    return Q(ceil(x * GRID), GRID)


def secants():
    from lower import bound

    val = bound()[-1]
    p = Q(val * 10**12 // 1, 10**12)
    with (HERE / "bounds.csv").open() as f:
        upper = {Q(row["lambda"]): Q(row["upper"]) for row in csv.DictReader(f)}
    candidates = [((y - p) / (r - 1), r) for r, y in upper.items() if r > 1]
    w, s = min(candidates)
    return p, upper[1], up(w), s


def ratio(c, m, v, steps=1024):
    # Energy in units of mu, so each eigenchannel has first moment 1.
    B = 2 * (1 + v)
    insist(1 <= m < 2 and 0 < c < 1 / m, "domain")

    def inverse(n, a):
        insist(a > c, "pole")
        return (n - (1 - c * n) ** 2 / (a - c)) / c

    # The tangent in the inverse variable holds on [0,1/c] for these frequencies.
    bottom = Q(3, 4)
    for i in range(steps):
        n0 = 2 - m + (2 * m - 2) * i / steps
        n1 = 2 - m + (2 * m - 2) * (i + 1) / steps
        a = B - 1 / (2 - n0)
        if a * n1 < 1:
            continue
        bottom = min(bottom, (2 - n1) ** 2 / inverse(n1, a))
    switch = 1 / (m * m + 2 * m / c)
    top = Q(3, 4)
    old = Q(1, 4)
    for i in range(steps):
        z0 = 1 / m + (B - 2 / m) * i / steps
        z1 = 1 / m + (B - 2 / m) * (i + 1) / steps
        cap = inverse(m, z1)
        top = min(top, (1 / cap + switch) / ((B - z0) ** 2 + switch))
        old = min(old, 1 / (cap * (B - z0) ** 2))
    result = min(top, bottom)
    insist(result > 0 and old > 0, "positive ratio")
    return inverse(Q(1), 1 + v), [(1 - x) / (1 + x) for x in (old, result)], bottom, top


def run():
    prior, b, w, s = secants()
    v = Q(5, 2) * (w - prior)
    print("p_lower p_upper w_upper secant_endpoint variance3 fisher_upper")
    print(prior, b, w, s, v, up(16 * (w - prior)))
    print("k C*1e8_up m*1e8_up old_angle new_angle ratio_low ratio_high (1e8)")
    for k in [3, 6, 8, 15]:
        c = Q(347, 1500) if k == 3 else Q(1, 6)
        t = 4 * v / (3 * k)
        m = 1 + w if k == 3 else 1 + Q(isqrt(t * GRID**2 // (1 + t)) + 1, GRID)
        insist(k == 3 or (m - 1) ** 2 * (1 + t) > t, "mass")
        A, (before, after), lo, hi = ratio(c, m, t)
        print(
            k,
            ceil(GRID * A / k),
            ceil(GRID * m),
            ceil(GRID * before),
            ceil(GRID * after),
            lo * GRID // 1,
            hi * GRID // 1,
        )


if __name__ == "__main__":
    run()
