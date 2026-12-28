"""One spatial step (2,3,3) -> (3,3,3) -> (4,3,3) at 27T/10.
All quantities are rational enclosures. No path file or model data are read.
"""

from fractions import Fraction as Q

P, R = Q(3, 2), Q(4, 3)
TIME = Q(27, 10)
C = TIME * Q(301, 20000)
X = Q(41888, 10000)
GRID = 10**12


def need(ok, what):
    if not ok:
        raise ArithmeticError(what)


def ceil(x):
    return -(-x * GRID // 1)


def root(x, n, upper=True):
    """Integer bisection for an n-th root on [0,2]."""
    need(0 <= x <= 2**n, "root")
    a, b = 0, 2 * GRID + 1
    while b - a > 1:
        j = (a + b) // 2
        if x.denominator * j**n <= x.numerator * GRID**n:
            a = j
        else:
            b = j
    return Q(b if upper else a, GRID)


def exp_bounds(x):
    need(0 <= x <= 11, "Taylor range")
    term = total = Q(1)
    for i in range(1, 81):
        term *= x / i
        total += term
    high = total + term * x / 81 / (1 - x / 82)
    return Q(total * GRID // 1, GRID), Q(ceil(high), GRID)


def thermal(x):
    """Bound log(1+exp(-x)) by the alternating logarithm series."""
    a, b = exp_bounds(x)
    need(a > 1, "alternation")
    return 1 / b - 1 / (2 * b**2), 1 / a - 1 / (2 * a**2) + 1 / (3 * a**3)


def bounds(m, odd):
    ps = (m - odd) * root(m - odd, 2) + odd * root(odd / 2, 2)
    pp = (m - odd) ** 2 + odd**2 / 2
    return Q(ceil(ps), GRID), R * ps - (pp - pp**2 / 2)


def run():
    # A one-atom tail admissible if the shift information is discarded.
    r = Q(7, 40)
    need((1 + r**2) ** 3 < exp_bounds(2 * C)[0] * (1 + r**3) ** 2, "one atom")
    old = R * (r**3 - r**6 / 2) - r**4
    print("one atom, lower bound x 1e12", old * GRID // 1)
    # Binary concentration gives M <= 1/32 if the following strict test passes.
    h = Q(1, 32)
    z = h * root(h, 2)
    ec = exp_bounds(2 * C)[1]
    need(ec * (1 + z) ** 2 < (1 + h) ** 3, "initial mass")
    U = thermal(X * TIME / 2)[1]
    eu = exp_bounds(4 * U)[1]
    print("ceilings x 1e12 for m, E, Z, K")
    for _ in range(3):
        m = root(ec * (1 + z) ** 2, 3) - 1
        e = root(eu * (1 + z) ** 2, 3)
        left = max(0, (1 + m - e) / 2)
        right = min(m, (1 + m - root(max(0, 2 - e**2), 2, False)) / 2)
        need(0 <= left <= right <= m, "odd interval")
        u = root(m, 2)
        need(P - 1 - m * u > (P * R - 1) * (1 + m * u) ** 2 * u, "convexity")
        candidates = [bounds(m, v) for v in (left, right)]
        z = min(z, max(a for a, _ in candidates))
        k = max(b for _, b in candidates)
        print(*(ceil(t) for t in (m, e, z, k)))
    y = Q(382, 100)
    late = thermal(TIME * y)[1]
    margin = TIME * (thermal(y)[0] - R * thermal(X)[1]) - late - k
    need(margin > 0, "time secant")
    print("secant slack x 1e12 rounded down", margin * GRID // 1)
    print("energy increment x 1e12 rounded up", ceil((k + late) / TIME))


if __name__ == "__main__":
    run()
