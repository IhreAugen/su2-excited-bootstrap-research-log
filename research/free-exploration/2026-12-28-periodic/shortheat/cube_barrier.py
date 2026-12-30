"""An obstruction from the all-even cube alone.
The small basis here is used for a LOWER bound and requires no high-energy fit.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import floor, ceil
from limit import expand, S, blocks, orbit, fusion, trial, demand
from bridge_floor import lower, upper, winding

ANCHORS = [(2154, 2064, 0, -747), (2435, 2215, 1500, -4153)]


def combine(values):
    # The three front faces at x are (x,b,A,c), (x,c,B,a), (x,a,C,b).
    def channels(i, j):
        return [v for v in fusion(i, j) if v <= 2]

    star = defaultdict(lambda: [0, 0, 0])
    for (i, u), (j, v), (k, w) in product(values.items(), repeat=3):
        if i[0] not in fusion(j[0], k[0]):
            continue
        p = v[0] * w[0]
        m, n, r = (p * y for y in u)
        for a, b, c in product(
            channels(j[3], k[1]), channels(k[3], i[1]), channels(i[3], j[1])
        ):
            row = star[a, b, c, i[2], j[2], k[2]]
            row[0] += m
            row[1] += n
            row[2] += r
    y = [0, 0, 0]
    for f, v in list(star.items()):
        a = star.get(f[3:] + f[:3])
        if a:
            for i in range(3):
                y[i] += v[i] * a[0]
    return [Q(n, (16 * S) ** 6) for n in y]


def moments(blocks, t, z, high):
    data = {}
    for c, (h, w, _) in blocks.items():
        col = [expand(h, w, t, z, k, high) for k in [0, 2, 4]]
        y = [3 * a + 12 * b + d for a, b, d in zip(*col)]
        for key in orbit(c):
            data[key] = y
    return combine(data)


def supports():
    h, w = trial()
    B = {k: v for k, v in blocks().items() if max(k) <= 2}
    print(
        "orbits labels states transitions",
        len(B),
        sum(len(orbit(k)) for k in B),
        sum(len(t[0]) for t in B.values()),
        sum(t[2] for t in B.values()),
    )
    for t, z, r, c in ANCHORS:
        integral, It, Iz = moments(B, t, z, False)
        J, Jt, Jz = moments(B, t, z, True)
        # Each derivative can be put on any one face, then multiplied by six.
        low = [Q(27, 2) * It / J + h - 108, Q(27, 2) * Iz / J - w]
        high = [Q(27, 2) * Jt / integral + h - 108, Q(27, 2) * Jz / integral - w]
        demand(low[0] > Q(r, 1000) and low[1] > 0, "gradient")
        fixed = (
            (h - 108 - high[0]) * t / 1000
            - (w + high[1]) * z / 1000
            + 6 * (w - h - Q("4.518"))
        )
        demand(integral > upper((Q(c, 1000) - fixed) * Q(4, 9)), "intercept")
        print(
            "anchor",
            t,
            z,
            "gradient floor x1e9",
            *(floor(10**9 * v) for v in low),
            "ceil",
            *(ceil(10**9 * v) for v in high),
            "intercept >",
            Q(c, 1000),
        )
    return Q("4.518") + h - w


def conclusion(k):
    winding()
    t = Q("2.27")
    a = 9 * lower(-Q("1.5") * t) + 12 * lower(-Q("2.25") * t)
    demand(a > upper(-Q("2.06") + Q(".747")) * (1 + a), "first")
    d = Q(".1823")
    g = Q("8.15")
    demand(
        upper(-Q(".75") * t) < d
        and 9 > g
        and 9 + 12 * d > g * (1 + 9 * d**2 + 12 * d**3),
        "endpoint",
    )
    demand(g > upper(Q("4.153") - Q("2.06")), "second")
    demand(
        Q(".99") < k < Q(".992") and Q("2.06") + Q(".72") * k < 2 * Q("4.16829") / 3,
        "time",
    )
    print("PASS log comparison above -2.06 + k(6-u), all T<=6.72")


if __name__ == "__main__":
    conclusion(supports())
