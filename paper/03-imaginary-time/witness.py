"""Thermal input to the two propagation lemmas, conditional on the finite operator certificates.

Only Python's standard library. The two rows of beta below are rounded *down*.
All inputs, their provenance, and the exact scope of this check appear in ENERGY.md.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import product

M = 24
RHO = Q(1, 10)
REF = Q(207, 200)
STAR = Q(901013, 10**7)
C = Q(4469, 1000)
COUNT = (9, 138, 162214, 9092226)
# Removed dimensions for q<=36 in the odd and even occupation classes, excluding vacuum.
DIM = {
    6: 9,
    9: 12,
    12: 126,
    15: 360,
    16: 9,
    18: 1674,
    20: 180,
    21: 7668,
    22: 72,
    23: 576,
    24: 28767,
    25: 144,
    26: 4788,
    27: 117976,
    28: 1404,
    29: 25344,
    30: 446580,
    31: 6120,
    32: 131742,
    33: 1669560,
    34: 36594,
    35: 683352,
    36: 6091530,
}
SCALE = 10**36


def check(ok):
    if not ok:
        raise ArithmeticError("insufficient bound")


@cache
def loops():
    """Nonbacktracking traces from the vertex spectrum, then logarithmic differentiation."""
    trace = [36 * (1 + (-1) ** i) for i in range(M)]
    for w in product((2, -2), (2, -1, -1), (2, -1, -1)):
        v = sum(w)
        a, b = 2, v
        for j in range(M):
            trace[j] += a
            a, b = b, v * b - 5 * a
    check(trace[0] == 108)
    coeff = [1]
    derivative = [0]
    for k in range(1, M):
        t, r = divmod(sum(i * trace[k // i] for i in range(1, k + 1) if k % i == 0), 2)
        check(not r and t >= 0)
        derivative.append(t)
        a, r = divmod(sum(derivative[i] * coeff[k - i] for i in range(1, k + 1)), k)
        check(not r and a >= 0)
        coeff.append(a)
    # At rho use C(rho) <= sum_{j<M} a_j rho^j plus a rigorous tail;
    # an ordered list of closed cycles bounds the whole product directly.
    cycles = [0]
    for j in range(1, M):
        m, r = divmod(derivative[j] - sum(i * cycles[i] for i in range(1, j) if j % i == 0), j)
        check(not r and m >= 0)
        cycles.append(m)
    weight = sum(x * RHO**k for k, x in enumerate(cycles)) + 108 * 5 ** (M - 1) * RHO**M / (1 - 5 * RHO)
    check(weight < Q(1, 8))
    return coeff, Q(8, 7) - sum(a * RHO**j for j, a in enumerate(coeff))


def upper(x):
    return Q(-(-x * SCALE // 1), SCALE)


def boltzmann(x):
    """Upper bound on exp(-x) for x>=0, by reciprocal Taylor partial sums."""
    check(x >= 0)
    a = Q(1)
    for i in range(40, 0, -1):
        a = 1 + a * x / (16 * i)
    return upper(1 / a**16)


def logplus(x):
    """Lower bound on log(1+exp(-x)) by two positive atanh terms."""
    check(0 < x < 6)
    a = Q(1)
    for i in range(48, 0, -1):
        a = 1 + a * x / i
    # Next and later positive terms have ratio <=6/50.
    from math import factorial

    a += x**49 / factorial(49) / (1 - Q(6, 50))
    z = 1 / (2 * a + 1)
    return 2 * (z + z**3 / 3)


def fee(r, e, beta, t):
    coeff, remainder = loops()
    check(remainder > 0)
    slope = 1 - r / REF
    check(slope > 0 and 2 * C * r <= (Q(37, 4) + 54 * STAR) / REF)
    high = [slope * q / 4 + C * r * r - 54 * STAR * r / REF for q in range(37, 40)]
    dims = tuple(
        sum(n for q, n in DIM.items() if lo < q <= hi)
        for lo, hi in ((0, 6), (6, 12), (12, 27), (27, 36))
    )
    check(dims == COUNT)
    extra = tuple(
        sum(coeff[j] for j in range(1, 13) if j % 2 == p) - sum(n for q, n in DIM.items() if q % 2 == p)
        for p in (1, 0)
    )
    check(min(extra) >= 0)
    z = boltzmann(3 * t * slope / 4)
    check(z <= RHO)
    series = sum(coeff[k] * z ** (k - 13) for k in range(13, M)) + remainder * z ** (M - 13) / RHO**M
    counts = [*dims, *extra, series]
    levels = [*(Q(b, 10**6) for b in beta), *high]
    check(levels == sorted(levels))
    heat = sum(n * boltzmann(t * b) for n, b in zip(counts, levels, strict=True))
    return e * t + Q(3, 2) * heat


def show(label, cost, budget):
    check(cost < budget)
    print(
        label,
        "ceil D * 10^12",
        -(-cost * 10**12 // 1),
        "floor slack * 10^12",
        (budget - cost) * 10**12 // 1,
    )


def main():
    short = (Q("0.62"), Q("0.000387241"), (1129518, 1439518, 2061318, 2487318))
    show("single", fee(*short, Q("11.08")), Q("0.0045"))
    far = (Q("0.66069"), Q("0.000727667"), (1038114, 1267155, 1823982, 2169016))
    T, u, delay = map(Q, ("12.078", "11.8", "1.9"))
    x, g, s = map(Q, ("4.729742347477", "0.015", "0.00879"))
    check(T >= u and 1 <= delay <= Q("2.107726"))
    show("early", fee(*far, u), logplus(x * u / T))
    show("late", fee(*far, delay * T), delay * s)
    print("certified propagation input, g/T =", g / T)


if __name__ == "__main__":
    main()
