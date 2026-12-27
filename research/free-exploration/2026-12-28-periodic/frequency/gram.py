"""Trace identities for the ordinary and adjacent-insertion kernels."""

from fractions import Fraction as Q
from math import factorial as f
from collections import Counter
from itertools import product


def splitK():
    """K0(m,m+l), indexed by (exponential rate in m, degree in m, degree in l)."""
    K = Counter()
    for a, c in [(Q(3, 2), Q(9, 16)), (-Q(1, 2), Q(3, 16))]:
        K[a, 0, 0] += c * 2 / a**3
        K[a, 0, 1] += c / a**2
        K[0, 0, 0] -= c * 2 / a**3
        K[0, 1, 0] -= c * 2 / a**2
        K[0, 2, 0] -= c / a
        K[0, 0, 1] -= c / a**2
        K[0, 1, 1] -= c / a
    return {k: v for k, v in K.items() if v}


def splitg():
    """g(m) + g(m+l) as an exponential polynomial on the same quadrant."""
    g = Counter()
    for d, t in [(Q(3, 2), Q(9, 16)), (Q(7, 2), Q(3, 16))]:
        c = t / 36 / d**2
        g[-d, 0, 0, 0] += c
        g[-d, -d, 0, 0] += c
        g[0, 0, 0, 0] -= 2 * c
        g[0, 0, 1, 0] += 2 * d * c
        g[0, 0, 0, 1] += d * c
    return g


def bound():
    h = Q()
    for ((a, i, j), v), ((b, m, n), w), ((c, d, power, r), t) in product(
        splitK().items(), splitK().items(), splitg().items()
    ):
        x = i + m + power
        y = j + n + r
        h += v * w * t / 16 * f(x) * f(y) / (6 - a - b - c) ** (x + 1) / (3 - d) ** (y + 1)
    return h


def hs(z):
    h = Q()
    pairs = [(Q(3, 2), Q(9, 16)), (Q(7, 2), Q(3, 16))]
    for (d, u), (e, v) in product(pairs, repeat=2):
        p = d + 3
        h += u * v / (d + e) * (1 + (p + 3) ** 2 / (p * p + z)) / (2 * p)
    return h / 18 / (9 + z) ** 2
