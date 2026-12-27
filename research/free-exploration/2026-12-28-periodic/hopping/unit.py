"""Rate and absolute majorant for the selected pressure terms at coupling one."""

from math import factorial, isqrt
from itertools import product
from pathlib import Path
from fractions import Fraction as F
import sys
from returns import check, load

HERE = Path(__file__).resolve().parent
sys.path.insert(1, str(HERE.parent / "frequency"))
from certificate import bern, ratio, compute  # noqa: E402
from rational import read_table, Q  # noqa: E402
from gram import splitK, splitg, hs  # noqa: E402


def as_f(x):
    return F(int(x.numerator), int(x.denominator))


def ceil_root(y):
    n = 10**16
    return F(1 + isqrt(y.numerator * n * n // y.denominator), n)


def lower(y):
    return y * 10**12 // 1


B = F(6287344, 10**9)
C = F(13, 10**5)
D = F(477, 10**8)
G = F(2945, 10**9)
P = F(655, 10**5)
PLO = F(649, 10**5)
PNEG = F(35, 10000)
A1 = B + C + 6 * B**2
A2 = D + G + 6 * B**3


def weighted_trace():
    # g(m) + g(m+l) on the diagonal l=0 gives 2g(m).
    return sum(
        v * t * factorial(i + p) / 8 / (3 - a - c) ** (i + p + 1)
        for ((a, i, j), v), ((c, d, p, r), t) in product(splitK().items(), splitg().items())
        if not j and not r
    )


def majorant():
    tr = weighted_trace()
    print("Tr g K_0", tr)
    h = ceil_root(F(1, 14**2 * 4 * 27))
    m1 = (1 + 6 * B) * h + ceil_root(C * C / 2)
    m2 = (6 * tr + 6 * B**2) * h + ceil_root(D * D / 2)
    print("per-step majorants", A1, A2)
    check(m1 * 10 < 11 * A1 and m2 * 10 < 11 * A2, "integrated norms")
    pos = F(784, 100000)
    neg = F(12, 10000)
    check(pos**2 > A1 * pos + A2 and neg**2 > A2 - A1 * neg, "two scalar roots")
    R = F(242, 100) * (pos**6 + neg**6) / 6
    check(R < F(1, 10**13), "starting bound")
    print("absolute sum L=6 below", -(-R * 10**16 // 1), "/10^16")
    print("scaled by 16*3*6^3*6 below", -(-R * 16 * 3 * 6**3 * 6 * 10**12 // 1), "/10^12")
    check(PNEG**2 > (C + 6 * B**2) * PNEG + A2, "unwanted roots")
    high = ceil_root(hs(4))
    check(high + C + 6 * high**2 + (D + G + 6 * high**3) / P < P, "high frequency")


def bottom():
    beta, eta = load()
    b = beta[0]
    check(beta[1] < B and eta[1] < -F(4295366, 10**8), "zero bracket")
    # The two terms which do not include lambda agree exactly at the
    # origin with the enclosures from limit.py.
    path = HERE.parent / "defect" / "limit.txt"
    pieces = {
        line.split()[0]: F(int(line.split()[-2]), int(line.split()[2]))
        for line in path.read_text().splitlines()
        if line.split()[1:2] == ["times"]
    }
    a = b * (1 + pieces["transverse"] + 6 * b)
    d = b**2 * (pieces["same"] + pieces["adjacent"] + 6 * b)
    check(d > 0 and a > 0 and a + d / PLO > PLO, "main branch")
    print("Rayleigh excess at 0.00649 >=", lower(a + d / PLO - PLO), "x 1e-12")


def projection():
    data = read_table(HERE.parent / "frequency" / "quadratics.json.xz")
    U, V, Z, g, d, c = data.values()
    x, gap, eps, top, res = compute(data)
    s = F(18, 100) * B
    rest = s + C + 6 * s * s + (D + G + 6 * s**3) / P
    check(rest < P, "complement")
    rows = [(Q(0), Q(1, 16)), (Q(1, 16), Q(1, 4)), (Q(1, 4), Q(1)), (Q(1), Q(4))]
    forms = [ratio(y, U) for y in (d, c, g)]
    for a, b in rows:
        angle = ceil_root(as_f(bern(*eps, a, b)[1]))
        d0, c0, g0 = [tuple(map(as_f, bern(*r, a, b))) for r in forms]
        # Oblique blocks estimated from the full HS norm; G is positive.
        dmin = -d0[1] - 2 * D * angle
        cmin = -c0[1] - 2 * C * angle
        gmin = 6 * g0[0] - G * angle
        check(0 < dmin < D and 0 < cmin < C and 0 < gmin < G, (a, b, "moments"))
        gain = max(G / 2, gmin)
        off = (
            ceil_root((C**2 - cmin**2) / 2)
            + (ceil_root((D**2 - dmin**2) / 2) + ceil_root(gain * (G - gain))) / P
        )
        # Scalar diagonal after using the signed amplitude.
        m = B / (1 + F(129, 1000) * as_f(a))
        rho = F(4295366, 10**8) + F(8, 10000) * as_f(a) - F(18, 100000) * as_f(b) ** 2
        check(0 < rho < 1 and 2 * rho * B < P, "increasing on [0,B]")
        diag = m + 6 * m**2 + (6 * m - rho) * m**2 / P - (1 - m / P) * cmin
        margin = P - diag - off**2 / (P - rest)
        check(margin > 0, (a, b, "separation"))
        print("interval", a, b, "Schur margin >=", lower(margin), "x 1e-12")


if __name__ == "__main__":
    bottom()
    majorant()
    projection()
