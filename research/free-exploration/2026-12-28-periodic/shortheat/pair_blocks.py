"""Two sources share an output block. Verify the reduction by a graph
Laplacian and a rank-one estimate from the vacuum pressure.
"""

from itertools import product, combinations
from math import isqrt, lcm
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(cond, *args):
    if not cond:
        raise ArithmeticError(args)


def line(t):
    v = (t // 9, t // 3 % 3, t % 3)
    return v


def edge(x, i):
    return (x[0] % 2) * 27 + (x[1] % 3) * 9 + (x[2] % 3) * 3 + i


@cache
def transforms():
    result = []
    for sw in (False, True):
        sigma = [0, 2, 1] if sw else [0, 1, 2]
        for d in product((1, -1), repeat=3):
            for t in map(line, range(18)):
                arr = []
                for i in range(54):
                    p = line(i // 3)
                    a = sigma[i % 3]
                    v = [
                        t[j] + d[j] * p[sigma[j]] - int(a == j and d[j] < 0)
                        for j in range(3)
                    ]
                    arr.append(edge(v, a))
                result.append(tuple(arr))
    check(len(set(result)) == 288, "group")
    return result


def squares():
    a = []
    for v in map(line, range(18)):
        for i, j in combinations(range(3), 2):
            w = list(v)
            w[i] += 1
            z = list(v)
            z[j] += 1
            a.append(tuple(sorted([edge(v, i), edge(v, j), edge(w, j), edge(z, i)])))
    return a


def image(w, g):
    return tuple(sorted(g[e] for e in w))


def lookup():
    table = {}
    for r in (HERE / "anchors36.txt").read_text().splitlines():
        i, m, _, _, k, *w = map(int, r.split())
        check(k == len(w) and k <= 8, "occupations")
        for g in transforms():
            u = image(w, g)
            check(table.setdefault(u, i) == i, "duplicate")
    return table


def enumerate_pairs():
    table = lookup()
    a = squares()
    ids = list(map(table.__getitem__, a))
    pairs = []
    for p, r in combinations(range(len(a)), 2):
        u, v = set(a[p]), set(a[r])
        s = sorted(u & v)
        check(len(s) <= 2, "overlap")
        ready = []
        for mask in product((0, 1), repeat=len(s)):
            w = tuple(sorted([*(u ^ v), *(2 * [b for b, x in zip(s, mask) if x])]))
            i = table[w]
            num = 3 ** sum(mask)
            den = 4 ** (1 + len(s))
            T = 1 + isqrt((num * 10**18 - 1) // den)
            ready.append((i, T))
        pairs.append((p, r, ready))
    return ids, pairs


def minors(B):
    # Symmetric Bareiss elimination on an integer matrix.
    n = len(B)
    prev = 1
    for j in range(n):
        pivot = B[j][j]
        if pivot <= 0:
            return j + 1, pivot
        for i in range(j + 1, n):
            for k in range(j + 1, i + 1):
                val, rem = divmod(pivot * B[i][k] - B[i][j] * B[k][j], prev)
                check(rem == 0, "Bareiss")
                B[i][k] = val
        prev = pivot
    return n, prev


def certify(pairs, ids, vals, scale, rho, L0, upper, *, projected=False):
    n = len(ids)
    Lap = [[0] * n for _ in range(n)]
    deg = [0] * n

    def rate(i, target, T):
        a, b = vals[ids[i]]
        c, d = vals[target]
        return (a * c - b * d) * T

    for p, r, modes in pairs:
        for k, w in modes:
            a, b = rate(p, k, w), rate(r, k, w)
            check(min(a, b) >= 0, "rates")
            if a + b == 0:
                continue
            c, rem = divmod(a * b, a + b)
            if upper and rem:
                c += 1
            Lap[p][p] += c
            Lap[r][r] += c
            Lap[p][r] -= c
            Lap[r][p] -= c
            deg[p] += a
            deg[r] += b
    # On phi^perp the extra square |sum x_i b_i|^2 is identically zero.
    if projected and not upper:
        extra = rho * scale * sum(vals[i][1] for i in ids) ** 2 / (4 * L0)
        old = (1 - rho**2) * sum(deg)
        check(0 < extra < old, "unconstrained constant direction")
        print("old correction / charge on ones, floor x1e9", extra * 10**9 // old)
    rank = Q(scale) if projected else rho * scale / (4 * L0)
    cost = 1 - rho**2
    unit = lcm(rank.denominator, cost.denominator)
    gain = int(unit * rank)
    charge = int(unit * cost)
    y = [vals[i][0 if projected else 1] for i in ids]
    for p in range(n):
        check(sum(Lap[p]) == 0, "zero sum")
        Lap[p] = [u * unit + gain * y[p] * y[j] for j, u in enumerate(Lap[p])]
        Lap[p][p] -= deg[p] * charge
    check(Lap == list(map(list, zip(*Lap))), "symmetric")
    return minors(Lap)


def check_blocks(data, vals, rate, den, L0, *, projected=False, bracket=False):
    scale, labels, rows, _ = data
    ids, pairs = enumerate_pairs()
    check(Counter(ids) == {3: 36, 7: 18}, "plaquette ids")
    count = Counter(len(r) for p, q, r in pairs)
    check(count == {1: 1125, 2: 288, 4: 18}, "intersections")
    check(len(pairs) == 54 * 53 // 2, "pairs")
    for j, core in enumerate(ids):
        weights = Counter()
        for p, q, terms in pairs:
            if j in (p, q):
                for k, t in terms:
                    check(k not in (3, 7) and labels[k][2] < 32, "non-core")
                    weights[k] += t
        check(not any(q for k, q, t in rows[core]), "core has no high transition")
        terms = {k: t for k, q, t in rows[core] if labels[k][2] < 32}
        check(terms == dict(weights), "coverage of reduced edges")
    check(labels[0] == (9, 1, 6) and labels[4] == (36, 1, 12), "lines")
    check(
        [t for k, q, t in rows[0] if k == 4 and q == 0] == [2 * scale],
        "8 quarter coefficients",
    )
    check(
        [t for k, q, t in rows[4] if k == 0 and q == 0] == [scale // 2],
        "2 quarter coefficients",
    )
    print(
        "shared targets",
        sum(n * j for j, n in count.items()),
        "by overlap",
        count[1],
        count[2],
        count[4],
    )
    n, pivot = certify(
        pairs, ids, vals, scale, Q(rate, den), L0, False, projected=projected
    )
    check(n == 54 and pivot > 0, "positive matrix")
    print("positive leading minors", n, "last bits", pivot.bit_length())
    control = ".71"
    if bracket:
        check(projected, "bracket on projected column")
        n, pivot = certify(
            pairs, ids, vals, scale, Q(71, 100), L0, False, projected=True
        )
        check(n == 54 and pivot > 0, "positive control")
        print("control rho=.71 at same weights: positive leading minors", n)
        control = ".70975"
    n, pivot = certify(
        pairs, ids, vals, scale, Q(control), L0, True, projected=projected
    )
    check(pivot < 0, "failed control")
    print(f"control rho={control} at same weights: negative leading minor", n)
