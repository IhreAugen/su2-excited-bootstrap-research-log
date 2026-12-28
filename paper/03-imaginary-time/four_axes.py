"""A rational four-axis sufficient condition. No imports from the full computational proof."""

from fractions import Fraction as Q
from math import isqrt

M = 10**6


def require(ok):
    if not ok:
        raise ValueError("window bound")


def stretch(c):
    # Find the first a=k/M in [0,1/2] for which (1-a)^(3/2)+a^(3/2)<1-c.
    def ok(k):
        a = Q(k, M)
        r = (1 - c) ** 2 - a**3 - (1 - a) ** 3
        return r > 0 and r * r > 4 * a**3 * (1 - a) ** 3

    lo, hi = 0, M // 2
    require(0 < c < Q(1, 4) and not ok(lo) and ok(hi))
    while hi - lo > 1:
        k = (hi + lo) // 2
        if ok(k):
            hi = k
        else:
            lo = k
    a = Q(hi, M)
    b = 4 * (a / (1 - a)) ** 3 * M * M
    u = isqrt(b.numerator // b.denominator) + 1
    require(u * u > b and (u - 1) ** 2 <= b)
    return hi, u


def doubled(s):
    # All entries are integers in units of 10^-6.
    require(0 < s < M // 4)
    den = 2 * (M - s) ** 2 - s * s
    return (M * s * s + den - 1) // den


def windows():
    d = [int(2 * Q(9, 2000) * M)]
    c = d[0]
    print("3 to 6, columns c, a and new cost in millionths")
    for _ in range(3):
        a, x = stretch(Q(c, M))
        print(c, a, x)
        d.append(x)
        c = 2 * c + x
    print("i window new_cost in millionths")
    W = []
    for i in range(16):
        s = sum(d[i + j] * 2 ** (3 - j) for j in range(4))
        d.append(doubled(s))
        print(i, s, d[-1])
        W.append(s)
    require(all(6 * W[j] < M for j in (0, 4, 8)))
    require(max(W[12:]) <= M // 32 and 8 * max(W[12:]) < M // 5)
    print("tail starting at length", 3 * 8, "satisfies 8 M_3 < 1/5")


if __name__ == "__main__":
    windows()
