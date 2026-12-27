"""Uniform integral bounds after the three local operators have been estimated."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from gram import bound, hs

A = F(129, 1000)
B = F(131, 1000)
BL = F(6287, 10**6)
BH = F(6288, 10**6)
Y = F(18, 100)
W = F(304, 1000)
J = F(26, 100)
LO = F(8, 10000)
CORR = F(18, 100000)
HI = F(106, 100000)
KLO = F(4, 10000)
KHI = F(6, 1000)
CD = F(477, 10**8)
CC = F(13, 100000)
CG = F(2945, 10**9)
END = F(43, 1000)
S0 = F(13082, 10**5)


def check(ok, arg):
    if not ok:
        raise ArithmeticError(arg)


def enclosure():
    print("6 Tr G(0)", 6 * bound())
    check(6 * bound() < CG, "trace of K g K")
    check(CD + BH * CC + CG + END * BH**2 < J * BL**2, "shifted operator")
    check(hs(16) < (W * BL) ** 2, "frequency tail")
    # Uniform norm on the disc in z=omega^2.
    delta = ((1 - F(1, 18)) ** (-2) - 1) / 126
    circle = F(22, 10000)
    check(2 * BL - F(1, 126) > 2 * circle and circle > 2 * delta, "resolvent")
    check(BL - circle > F(4, 1000), "eigenvalue modulus")
    t = 1 / (14 * (9 - F(3, 4) ** 2))
    gram = t * F(4, 3) ** 3 / 84
    sz = 2 * (2**7 * F(43, 1000) + t * 2**5 * F(53, 100) + 6 * gram)
    check(sz < F(4, 1000) ** 2 * 10**6, "analytic amplitude")
    gap = F(45, 10000)
    check(BL * (1 - B / 100) - (F(1, 126) - BL + F(1, 60000)) > gap, "gap near zero")
    m = 3 * F(1, 126) / 81 + 1 / (600**2 * gap)
    check(S0 - m / (100 * BL) > A, "near zero envelope")
    print("local and tail estimates OK")


def tail(k):
    return 4 * Y**k + 4 * W**k / (F(32, 25) * k - 1)


def root(x):
    j = 10**15
    n = isqrt(x.numerator * j * j // x.denominator)
    return F(n, j), F(n + 1, j)


def moments(L):
    # L=1, integrate on positive half-axis. Use only pi < 22/7 for the upper bounds.
    low = F(2, 3) / root(B)[1]
    high = F(11, 7) / root(A)[0]
    for j in range(1, L):
        low *= (j + 1) / (j + F(3, 2))
        high *= (j - F(1, 2)) / j
    low1 = low / (B * (2 * L + 3))
    high1 = high / (A * (2 * L - 3))
    high2 = 3 * high1 / (A * (2 * L - 5))
    return low, low1, high, high1, high2


def ratios():
    L = 9
    m0, m1, u0, u1, u2 = moments(L)
    left = L * (LO * m1 - CORR * u2 - J * tail(L - 2)) / (u0 + tail(L))
    right = L * (HI * u1 + J * tail(L - 2)) / m0
    print("lower at L=9 >", (left * 10**8) // 1, "/ 10^8")
    print("upper at L=9 <", (right * 10**8) // 1 + 1, "/ 10^8")
    check(KLO < left and right < KHI, "integral comparison at starting period")
    check(W < F(10, 13), "tail quotients")


def finite():
    root = Path(__file__).resolve().parent.parent
    belts = {
        int(row[0]): 2 * F(row[2])
        for line in (root / "belt.txt").read_text().splitlines()[1:]
        if (row := line.split())
    }
    extra = {
        int(n): F(v)
        for line in (root / "defect" / "joins.txt").read_text().splitlines()
        for name, n, v in [line.split()]
        if name == "total"
    }
    rlo = F(42953669900, 10**12)
    rhi = F(42953670490, 10**12)
    for L in range(3, 9):
        ratio = -extra[L] / belts[L]
        if L == 3:
            check(0 < ratio < rlo, "exceptional first size")
        else:
            check(rhi + KLO / L < ratio < rlo + KHI / L, L)
        print("finite", L, "ratio x 10^12 between", ratio * 10**12 // 1, -(-ratio * 10**12 // 1))


if __name__ == "__main__":
    enclosure()
    ratios()
    finite()
