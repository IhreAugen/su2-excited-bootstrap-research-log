"""Pointwise axial bounds for the even integrand with p=4/3 and 8/3."""

from fractions import Fraction as Q
from math import factorial


def need(b, what):
    if not b:
        raise ArithmeticError(what)


def power(v, m):
    s = [Q(1)]
    for _ in range(m):
        out = [Q(0)] * (len(s) + len(v) - 1)
        for i, x in enumerate(s):
            for j, y in enumerate(v):
                out[i + j] += x * y
        s = out
    return s


def test(p, beta, n=16):
    def upper(i):
        if i == 0:
            return Q(1)
        if i == 1:
            return p / 4
        r = Q(2) if p < 2 else p**2
        return p * (3 * p - 2) * r ** (i - 2) / (4**i * factorial(i) ** 2)

    def lower(i):
        return (
            Q(1)
            if i == 0
            else ((1 - beta) * 4**i + 4 * (1 + beta)) / (8 * factorial(i) ** 2)
        )

    x = Q(3)
    v = [upper(i) for i in range(n + 1)]
    t = x * upper(n + 1) / upper(n)
    need(0 < t < 1, "tail")
    v[-1] /= 1 - t
    a = power(v, 3)
    b = power([lower(i) for i in range(n + 1)], (p * 3 / 4).numerator)
    s = [y - z for y, z in zip(b + [Q(0)] * (len(a) - len(b)), a, strict=True)]
    need(not any(s[:3]), "leading orders")
    m = s[3] + sum(min(Q(0), z) * x ** (i + 1) for i, z in enumerate(s[4:]))
    print(p, beta, "order 3", s[3], "lower x1e10", m * 10**10 // 1)
    need(m > 0, "order 3")


def main():
    test(Q(4, 3), Q(4, 9))
    test(Q(8, 3), Q(2, 9))


if __name__ == "__main__":
    main()
