"""A lower bound on the scalar-tilt + four-link Holder majorant itself.
No thermal upper-bound data are read. All calculations use integer bounds.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import floor, isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / x) for x in ("eighth", "ratios")]
from check import exponential, SCALE, demand, up
from moments8 import inputs

S = 10**21
WINDOW = [(2262, 1860, 0, 151), (2546, 1992, 150, 242)]


def trial():
    _, g, h, w = inputs(8, 0)[0]
    v = [0, 1000000, 1503248, 1877537, 2205851, 2531968, 2779242, 2861691, 2512584]

    def dot(A):
        return sum(x * y * A[i, j] for i, x in enumerate(v) for j, y in enumerate(v))

    demand(dot(g) > 0 and all(g[0, j] == 0 for j in range(1, 9)), "vacuum overlap")
    a, b = dot(h) / dot(g), dot(w) / dot(g)
    demand(Q("4.518") + a - b > Q("0.99"), "dilation")
    print("trial h w floors x1e10", floor(10**10 * a), floor(10**10 * b))
    return a, b


def orbit(v):
    return sorted({w[k:] + w[:k] for w in (v, v[::-1]) for k in range(4)})


def fusion(a, b):
    return range(abs(a - b), a + b + 1, 2)


def q(x):
    return x * (x + 2)


def transition(n, m, charge):
    if any(abs(a - b) != 1 for a, b in zip(n, m)):
        return Q(0)
    v = Q(1, 4)
    for i, l0 in enumerate(charge):
        j = (i + 1) % 4
        a, b = n[i], n[j]
        s, t = m[i] - a, m[j] - b
        v *= Q(
            2 * (a + 1 + s) * (b + 1 + t) - s * t * (q(l0) - q(a) - q(b)),
            4 * (a + 1 + s) * (b + 1),
        )
    demand(v >= 0, "edge")
    return v


def forest(c, ns):
    h = [sum(map(q, n)) for n in ns]
    r = range(len(ns))
    w = [[transition(n, m, c) for m in ns] for n in ns]
    demand(w == list(map(list, zip(*w))), "adjoint")
    edges = sorted(
        (h[i] + h[j], -w[i][j], i, j) for i in r for j in range(i) if w[i][j]
    )
    group = [{i} for i in r]
    count = 0
    for _, _, i, j in edges:
        if group[i] == group[j]:
            continue
        if sum(w[x][y] != 0 for x in group[i] for y in group[j]) != 1:
            continue
        united = group[i] | group[j]
        for k in united:
            group[k] = united
        count += 1
    for i in r:
        for j in r:
            if j not in group[i]:
                w[i][j] = Q(0)
    demand(sum(x != 0 for row in w for x in row) == 2 * count, "induced")
    return h, w, count


def blocks():
    g = defaultdict(list)
    for n in product(range(3), repeat=4):
        for c in product(*(fusion(a, b) for a, b in zip(n, n[1:] + n[:1]))):
            if min(orbit(c)) == c:
                g[c].append(n)
    return {k: forest(k, ns) for k, ns in sorted(g.items())}


def triples(B):
    ids = {u: j for j, v in enumerate(B) for u in orbit(v)}
    d = Counter()
    for i, s in enumerate(B):
        n = len(orbit(s))
        for t, j in ids.items():
            for r in product(*(fusion(a, b) for a, b in zip(s, t))):
                if r in ids:
                    d[i, j, ids[r]] += n
    demand(all(d[i, j, k] == d[k, i, j] == d[j, i, k] for i, j, k in d), "fusion")
    print(
        "forest sectors, states, edges, triples",
        len(B),
        sum(len(v[0]) for v in B.values()),
        sum(v[2] for v in B.values()),
        sum(d.values()),
    )
    return list((i, j, k, n) for (i, j, k), n in d.items())


def expand(h, w, t, z, v, hi):
    # exp(t(8I-h)+z v L) and its two nonnegative trace insertions.
    r = range(len(h))

    def div(x, d):
        return up(x, d) if hi else x // d

    def edge(a):
        return isqrt((a.numerator * S * S) // a.denominator) + int(hi and a != 0)

    def mm(a, b, d):
        cols = list(zip(*b))
        return [
            [div(sum(x * y for x, y in zip(row, col)), S * d) for col in cols]
            for row in a
        ]

    a = [[(32 - h[i]) * S // 4 if i == j else 0 for j in r] for i in r]
    b = [[v * edge(w[i][j]) for j in r] for i in r]
    M = [[div(t * a[i][j] + z * b[i][j], 128000) for j in r] for i in r]
    demand(min(map(min, M)) >= 0 and max(map(sum, M)) <= S // 2, "row sum")
    x = [[int(i == j) * S for j in r] for i in r]
    for k in range(22, 0, -1):
        x = mm(M, x, k)
        for i in r:
            x[i][i] += S
    if hi:
        for row in x:
            for j in r:
                row[j] += 1
    for _ in range(7):
        x = mm(x, x, 1)
    return (
        sum(x[i][i] for i in r),
        div(sum(x[i][i] * a[i][i] for i in r), S),
        div(sum(x[i][j] * b[j][i] for i in r for j in r), S),
    )


def sums(B, rows, t, z, hi):
    data = []
    for h, w, _ in B.values():
        cols = [expand(h, w, t, z, k, hi) for k in (0, 2, 4)]
        data.append([3 * a + 4 * b + c for a, b, c in zip(*cols)])
    out = [0] * 3
    for i, j, k, n in rows:
        u = n * data[i][0] * data[j][0]
        for y in range(3):
            out[y] += u * data[k][y]
    return [Q(y, (8 * S) ** 3) for y in out]


def main():
    h, w = trial()
    B = blocks()
    rows = triples(B)
    for t, z, sl, threshold in WINDOW:
        integral, a, b = sums(B, rows, t, z, False)
        J, c, d = sums(B, rows, t, z, True)
        # Phi=9/2 log integral -108*t, before adding the residual trial.
        low = [Q(27, 2) * a / J - 108 + h, Q(27, 2) * b / J - w]
        high = [Q(27, 2) * c / integral - 108 + h, Q(27, 2) * d / integral - w]
        slope = Q(sl, 100)
        demand(low[0] > slope and low[1] > 0, "derivatives")
        fixed = (
            (h - 108 - high[0]) * t / 1000
            + (-w - high[1]) * z / 1000
            + 6 * (w - h - Q("4.518"))
        )
        goal = Q(threshold, 100) - 3 * slope
        lower = Q(2, 9) * (goal - fixed)
        demand(lower > 0 and integral * exponential(lower)[0] > SCALE, "intercept")
        print(
            "anchor",
            t,
            z,
            "gradient floors x1e9",
            *(floor(10**9 * x) for x in low),
            "ceilings",
            *(up(10**9 * x.numerator, x.denominator) for x in high),
            "intercept above",
            goal,
        )
    # 9*exp(1.51)/(exp(4.5)+9)>0.4
    demand(
        9 * Q(SCALE, exponential(Q("1.51"))[1])
        > Q("0.4") * (Q(SCALE, exponential(Q("4.5"))[0]) + 9),
        "ratio",
    )
    demand(
        Q("0.4") * SCALE > exponential(Q("0.99"))[1]
        and 4 * Q("0.7") ** 3 > Q("1.04") ** 2
        and exponential(Q(10, 3))[1] < SCALE * Q("0.04"),
        "early",
    )
    print("PASS obstruction above 0.4, even with an auxiliary vacuum subtraction")


if __name__ == "__main__":
    main()
