"""All-frequency spectral bounds via rational functions and Bernstein coefficients."""

from math import isqrt
from pathlib import Path
from rational import P, Q, X, cut, read_table, guard


def tidy(p, q):
    n, d = cut(p, q)
    return n / d[0], d / d[0]


def ratio(a, b):
    return tidy(a[0] * b[1], a[1] * b[0])


def mul(a, b):
    return tidy(a[0] * b[0], a[1] * b[1])


def add(a, b):
    return tidy(a[0] * b[1] + a[1] * b[0], a[1] * b[1])


def neg(a, t=-1):
    return a[0] * t, a[1]


def compute(dat):
    """Rayleigh quotient, gap to residual spectrum, angle, Temple upper bound, corrected ratio."""
    U, V, Z, G, D, C = dat.values()
    for name, (n, d) in dat.items():
        guard(d[0] == 1 and min(d) > 0 and n, name)
    guard(bern(*U, 0, 16)[0] > 0, "trial norm")
    x = ratio(V, U)
    v = add(ratio(Z, U), neg(mul(x, x)))
    y = add((P([1]), 14 * (9 + X)), neg(x))
    gap = add(x, neg(y))
    eps2 = ratio(v, mul(gap, gap))
    high = add(x, ratio(v, gap))
    signed = add(add(D, neg(G, 6)), mul(x, C))
    res = neg(ratio(signed, mul(x, V)))
    print("ratio", res[0].degree(), res[1].degree(), flush=True)
    return x, gap, eps2, high, res


def bern(p, q, a, b):
    """Bound p/q by the min/max ratios of corresponding Bernstein coefficients."""
    n = max(p.degree(), q.degree())

    def recast(g):
        h = g(a + (b - a) * X)
        r = P(list(h)[::-1]).left_shift(n + 1 - len(h))
        return r(1 + X)

    y = recast(q)
    z = recast(p)
    if len(y) != n + 1 or not min(y) > 0:
        raise ArithmeticError(("denominator", a, b))
    v = [z[i] / t for i, t in enumerate(y)]
    return min(v), max(v)


def taylor5(p, q):
    """Taylor polynomial at the origin, degree five."""
    n = 6
    r = P()
    for i in range(n):
        r += P([((p - r * q)[i] / q[0])]).left_shift(i)
    return r


A = Q(129, 1000)
BL = Q(6287, 10**6)
BH = Q(6288, 10**6)
beta0 = Q(628734371264639596, 10**20)
rho0 = Q(42953669900, 10**12)
rho1 = Q(42953670490, 10**12)
LO = Q(8, 10000)
CR = Q(18, 100000)
HI = Q(106, 100000)
CD = Q(477, 10**8)
CC = Q(13, 100000)
CG = Q(2945, 10**9)


def hsf():
    pairs = [(Q(3, 2), Q(9, 16)), (Q(7, 2), Q(3, 16))]
    val = P(), P([1])
    for d, u in pairs:
        for e, v in pairs:
            p = d + 3
            val = add(
                val,
                ((p * p + X + (p + 3) ** 2) * (u * v / (d + e) / p / 36), (p * p + X) * (9 + X) ** 2),
            )
    return val


def root(z):
    unit = 10**18
    return Q(isqrt(int(z.numerator * unit**2 // z.denominator)) + 1, unit)


def upper_error(a, b, x, eps2, res):
    lo, hi = bern(*x, a, b)
    u, v = bern(*eps2, a, b)
    j, h = bern(*res, a, b)
    e = root(v)
    bound = (e * (2 * CD + CG + 2 * BH * CC) + BH * e * e * (CC + 2 * BH * max(abs(j), abs(h)))) / lo**2
    guard(0 < lo <= hi and 0 <= u <= v and j <= h, "trial brackets")
    print(
        "z",
        a,
        b,
        "sin <=",
        ceil(e, 15),
        "x 1e-15",
        "amplitude error <=",
        ceil(bound, 15),
        "x 1e-15",
        flush=True,
    )
    return bound


def ceil(r, n):
    return -((-int(r.numerator) * 10**n) // int(r.denominator))


def floor(r, n):
    return -ceil(-r, n)


def verify(x, gap, eps2, high, res):
    b = bern(*gap, 0, 16)[0]
    guard(b > 0, "simple top eigenvalue")
    u = bern(*add(hsf(), neg(mul(x, x))), 0, 16)[1]
    guard(u < (BL * Q(18, 100)) ** 2, "nonprincipal square trace")
    h = bern(high[0] * (1 + A * X), high[1], Q(1, 100), 16)[1]
    guard(h < beta0, "principal upper envelope")
    print("gap >=", floor(b, 12), "x 1e-12")
    print("secondary square trace <=", ceil(u, 12), "x 1e-12")
    print("principal times 1+0.129z <=", ceil(h, 12), "x 1e-12 (z >= 0.01)")

    p, q = res
    t = taylor5(p, q)
    rem = max(abs(v) for v in bern(p - t * q, q, 0, Q(1, 8)))
    e = upper_error(0, Q(1, 8), x, eps2, res)
    # Exact amplitude is bounded by 10^6 on |z| <= 1/2.
    N = 30
    tail = Q(10**6, 4**N * 3)
    error = 32 * N**2 * (e + rem + tail) + Q(4 * 10**6, 4**N)
    t0, t1 = bern((t - t[0]).right_shift(1), P([1]), 0, Q(1, 16))
    guard(LO < t0 - error and t1 + error < HI, "slope")
    print("degree five remainder <=", ceil(rem, 16), "x 1e-16")
    print("secant range x 1e12", floor(t0 - error, 12), ceil(t1 + error, 12))
    print("derivative range x 1e12", floor(t[1] - error, 12), ceil(t[1] + error, 12))
    lower = (t[1] - error) / (2 * Q(13083, 10**5))
    upper = (t[1] + error) / (2 * Q(13082, 10**5))
    print("limit of L times excess x 1e12", floor(lower, 12), ceil(upper, 12))
    guard(lower > Q(38, 10000) and upper < Q(4, 1000), "first correction")
    for a, b in [(Q(1, 16), 1), (1, 4), (4, 9), (9, 16)]:
        e = upper_error(a, b, x, eps2, res)
        low = bern(p - q * (rho1 + LO * X - CR * X**2), q, a, b)[0]
        high = bern(q * (rho0 + HI * X) - p, q, a, b)[0]
        print("two margins >=", floor(low - e, 12), floor(high - e, 12), "x 1e-12", flush=True)
        guard(low > e and high > e, (a, b, "envelopes"))


if __name__ == "__main__":
    data = read_table(Path(__file__).with_name("quadratics.json.xz"))
    verify(*compute(data))
