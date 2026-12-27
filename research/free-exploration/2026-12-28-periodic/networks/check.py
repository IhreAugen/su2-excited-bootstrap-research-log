"""Checks of the rational estimates. The interval weights from the original
spin expansion are common input to both treatments of the last convolution.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import comb

import budget as b

from audit import audit as enumerate_dual


def check(condition, details):
    if not condition:
        raise ArithmeticError(details)


def six_faces():
    # The opposite pairs are (0,3),(1,4),(2,5); tag edge (0,1).
    # On a gap between two insertions the pressure integrand is a pure exponential.
    gamma = Q(3, 4) - b.A / 4 - b.C
    total = Q()
    for order in permutations(range(6)):
        left = set()
        p = Q(1)
        for i in order[:-1]:
            left.add(i)
            cut = sum(j % 3 != k % 3 for j in left for k in range(6) if k not in left)
            rate = gamma * cut
            if (0 in left) != (1 in left):
                rate -= b.SIGMA - b.C
            check(rate > 0, order)
            p /= rate
        total += p
    return total * b.T**6 / 4**5


def direct(n):
    # For exp(ell*u) use the plateau and both ramps.  The fixed-u
    # integral is exp(-h*u)/s^2 + (u+2/s)/h -
    # 1/h^2 + (1/h^2-2/(s*h)) exp(-h*u).
    s = b.S
    value = Q()
    for k, weight in b.weights().items():
        h = s - k
        value += weight * (
            Q(n, 1) / (h * s) + 2 / (s * h) - 1 / h**2 + (k / s) ** n * (1 / s - 1 / h) ** 2
        )
    return 3 * b.X * value


def main():
    items = enumerate_dual(26)
    check(items == b.count(26), "dual boundaries")
    print("dual and face counts agree", sum(r[0] for r in items.values()))
    cube = six_faces()
    g = Q(3, 4) - b.A / 4 - b.C
    old = b.density(b.surface_graph([(0, 0, 0)]), g)
    check(cube == b.evaluate({(p - b.SIGMA + b.C, k): c * b.T**6 for (p, k), c in old.items()}), "cube")
    print("cut vs density", cube)
    nfaces = []
    # Below the large-k range a violated bound would force at most 54
    # sites.  Check the cubed edge-isoperimetric inequality at all sizes.
    for k in range(2, 65):
        m = 8 * (k - 1) // 5 + 1
        nfaces.append(4 * k - 2 * m)
    for v in range(8, max(nfaces) + 1):
        check((v + 16) ** 3 <= 216 * v * v, v)
    print("maximum site count in small-case contradiction", max(nfaces))
    rows = b.columns(b.S, b.X)
    mix = b.estimate(b.S, b.SIGMA)
    p = Counter(
        {
            j: sum(rows[i][j] for i in [2, 3]) + 3 * b.H * (b.X * mix[j] + Q(j == 1, 4))
            for j in [1, 2, 3]
        }
    )
    worst = Q()
    for n in range(1, 160):
        val = direct(n)
        alt = (
            3
            * b.X
            / b.S**2
            * sum(
                w * sum((n - j + 1) * (k / b.S) ** j for j in range(2, n + 1))
                for k, w in b.weights().items()
            )
        )
        check(val == alt and val >= 0, ("time", n, val, alt))
        ratio = (val + sum(comb(n, j) * p[j] / b.S**j for j in p)) / ((1 + b.B / b.S) ** n - 1)
        check(ratio < 1, ("degree", n, ratio))
        worst = max(worst, ratio)
    b.show("direct overlap through degree 159", worst)
    # A looser exponential bound that loses the overlap plateau fails.
    s0 = b.S - b.SIGMA * Q(5, 8)
    naive = 3 * b.X * (Q(1, 4) / (s0 - b.SIGMA) + Q(3, 4) / (s0 + Q(1, 2)) - 1 / s0) / b.B
    print("failed crude linear comparison", naive)
    check(naive > 1, "earlier failed comparison")


if __name__ == "__main__":
    main()
