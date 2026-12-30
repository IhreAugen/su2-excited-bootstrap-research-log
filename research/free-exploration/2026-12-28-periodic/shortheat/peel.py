"""A physical finite-temperature bound from balanced face elimination, r=1.
Integer upper enclosures for the kernel, the Haar quadrature and the final trace.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb, factorial, isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ratios"))
from check import demand, exponential, SCALE, up

SIDES = (2, 3, 3)
SITES = list(product(*map(range, SIDES)))
RHO = Q(17, 27)
TIME = Q(9, 8)
DEGREE = 7
BUDGET = Q("25.28")
GROUND = Q("4.47")
UNIT = 10**15
CUTS = [
    ("5", "9.50", 2100),
    ("5.25", "8.92", 1130),
    ("5.5", "8.41", 650),
    ("5.75", "7.96", 400),
    ("5.85", "7.79", 332),
    ("6", "7.55", 257),
]


def advance(v, d):
    return tuple((x + int(i == d)) % SIDES[i] for i, x in enumerate(v))


def peeling(order, reverse):
    a, b, c = order
    known = set()
    for v in SITES:
        if v[a] + 1 < SIDES[a] or v[b] == v[c] == 0:
            known.add((v, a))
        if v[a] == 0 and (v[b] + 1 < SIDES[b] or v[c] == 0):
            known.add((v, b))
        if v[a] == v[b] == 0:
            known.add((v, c))
    demand(len(known) == 20, "seed links")
    faces = [(v, i, j) for i, j in combinations(range(3), 2) for v in SITES]
    if reverse:
        faces.reverse()
    rows = []
    while len(known) < 54:
        for v, i, j in faces:
            sides = {(v, i), (v, j), (advance(v, i), j), (advance(v, j), i)}
            demand(len(sides) == 4, "square")
            unused = sides - known
            if len(unused) == 1:
                e = unused.pop()
                rows.append(((v, i, j), e))
                known.add(e)
                break
        else:
            raise ArithmeticError("no face available")
    return rows


def coverage():
    pf = Counter()
    pe = Counter()
    for p, a in (((0, 1, 2), 4), ((2, 0, 1), 5)):
        for rev, b in ((False, 4), (True, 5)):
            rows = peeling(p, rev)
            demand(len(rows) == 34, "length")
            print(
                "peel",
                *p,
                int(rev),
                "x faces",
                sum(i == 0 for (_, i, _), _ in rows),
                "x links",
                sum(d == 0 for _, (_, d) in rows),
            )
            for perm in ((0, 1, 2), (0, 2, 1)):
                for shift in SITES:

                    def at(v):
                        return tuple(
                            (v[k] + s) % n for k, s, n in zip(perm, shift, SIDES)
                        )

                    for (v, i, j), (w, d) in rows:
                        pf[at(v), *sorted((perm[i], perm[j]))] += a * b
                        pe[at(w), perm[d]] += a * b
    for counts in (pe, pf):
        demand(
            len(counts) == 54 and set(counts.values()) == {81 * 36 * RHO}, "balanced"
        )
    print("face and edge coverage", RHO)


def heat():
    # Polynomial in 1+x. Bare k_t is expanded in U_n(x).
    n = DEGREE + 1
    a = [1] + [0] * n
    b = [0] * (n + 1)
    total = [0] * (n + 1)
    offset = 0
    for i in range(n):
        lo, hi = exponential(TIME * i * (i + 2) / 4)
        c = up(hi * UNIT, SCALE)
        demand(c * SCALE - lo * UNIT < 2 * SCALE, "heat rounding")
        offset += 2 * (i + 1) ** 2
        total = [x + (i + 1) * c * y for x, y in zip(total, a)]
        a, b = [2 * (y - x) - z for x, y, z in zip(a, [0] + a[:-1], b)], a
    ratio = Q((n + 2) ** 2, (n + 1) ** 2) * Q(
        exponential(TIME * (2 * n + 3) / 4)[1], SCALE
    )
    demand(0 < ratio < 1, "series ratio")
    rem = Q((n + 1) ** 2 * exponential(TIME * n * (n + 2) / 4)[1], SCALE) / (1 - ratio)
    total[0] += offset + ceil(rem * UNIT)
    demand(total[-1] == 0 and min(total[:-1]) > 0, "positive expansion")
    print("shifted heat coefficients x", UNIT, *total[:-1])
    return total[:-1]


def magnetic():
    # B(r) >= I_0(v sqrt(r)) on 0<=r<=1.
    base = (TIME / RHO) ** 2 / 4
    z = Q(1)
    m = 12
    B = []
    for i in range(m + 1):
        B.append(z)
        z *= base / (i + 1) ** 2
    B[0] += z / (1 - base / (m + 2) ** 2)
    c = sum(x / (i + 1) for i, x in enumerate(B))
    A = [RHO * x / c for x in B]
    A[0] += 1 - RHO
    mu = [
        sum(
            x
            * sum(
                Q(comb(j, k) * (-1) ** (j - k) * 2**k, i + k + 1) for k in range(j + 1)
            )
            for i, x in enumerate(A)
        )
        for j in range(DEGREE + 1)
    ]
    demand(mu[0] == 1 and min(mu) > 0, "magnetic moments")
    print("magnetic mass ceiling x", UNIT, ceil(c * UNIT))
    return c, [ceil(z * UNIT) for z in mu]


def nodes():
    # cos(j*pi/32), in intervals of width at most 2 grid units.
    def angle(j, n):
        if j == 0:
            return UNIT, UNIT
        if 2 * j == n:
            return 0, 0
        if 2 * j > n:
            a, b = angle(n - j, n)
            return -b, -a
        a, b = angle(j, n // 2)
        return isqrt((UNIT + a) * UNIT // 2), 1 + isqrt((UNIT + b) * UNIT // 2)

    xs = [angle(j, 32) for j in range(1, 32)]
    sq = [
        (min(a * a, a * b, b * b) // UNIT, up(max(a * a, b * b), UNIT)) for a, b in xs
    ]
    w = [up(UNIT - a, 16) for a, b in sq]
    demand(min(w) > 0 and sum(w) >= UNIT, "Haar weights")
    return xs, sq, w


def mul(x, y):
    demand(x >= 0 and y >= 0, "directed product")
    return up(x * y, UNIT)


def bond(k, mu, xs, sq, i, j):
    o = UNIT + up(max(a * b for a in xs[i] for b in xs[j]), UNIT)
    l, h = sq[i]
    u, v = sq[j]
    s2 = mul(UNIT - l, UNIT - u)
    gap = max(0, l - v, u - h)
    g = UNIT - (l + u) // 2 - gap * gap // (8 * UNIT)
    # Integral of (1+xy+s t)^m times the normalized magnetic mixture.
    p = [UNIT]
    for _ in range(DEGREE):
        p.append(mul(p[-1], o))
    y = [UNIT, g]
    for m in range(2, DEGREE + 1):
        y.append(mul(y[-2], s2))
    return sum(
        mul(
            k[m],
            sum(comb(m, r) * mul(p[m - r], mul(y[r], mu[r])) for r in range(m + 1)),
        )
        for m in range(DEGREE + 1)
    )


def cube(k, mu):
    xs, sq, w = nodes()
    r = range(len(w))
    D = [[bond(k, mu, xs, sq, i, j) ** 2 for j in r] for i in r]
    # K_4,4 minus a matching. Contract one colour, then the other.
    C = {
        (i, j, l): sum(a * b * c * d for a, b, c, d in zip(w, D[i], D[j], D[l]))
        for i, j, l in combinations_with_replacement(r, 3)
    }
    count = 0
    for a, b, c, d in combinations_with_replacement(r, 4):
        copies = 24 // prod(factorial(v) for v in Counter((a, b, c, d)).values())
        count += (
            copies
            * w[a]
            * w[b]
            * w[c]
            * w[d]
            * C[b, c, d]
            * C[a, c, d]
            * C[a, b, d]
            * C[a, b, c]
        )
    return Q(count, UNIT**32)


def results():
    for a, b, n in CUTS:
        T, e, M = Q(a), Q(b), n * 10**12
        delta = (T - TIME) * e - BUDGET
        demand(delta > 0, "positive decay")
        ep = Q(exponential(delta)[1], SCALE)
        demand(ep < Q("1e-5"), ("energy", a))
        p = T / TIME
        u, v = p.numerator, p.denominator
        # [(p-1)^(p-1)/p^p]^v times the trace budget to power u.
        risk = (
            Q((u - v) ** (u - v) * v**v, u**u * M ** (u - v))
            * Q(SCALE, exponential(BUDGET)[0]) ** u
        )
        demand(risk < Q("1e-5") ** v, ("rank", a))
        print("T", a, "energy", b, "ceil x1e12", ceil(ep * 10**12), "rank", M)
    demand(
        Q(exponential((5 - TIME) * Q("9.49") - BUDGET)[0], SCALE) > Q("1e-5"),
        "control energy",
    )
    print("control: at T=5 and 9.49 the stated log bound does not suffice")


def main():
    coverage()
    k = heat()
    c, mu = magnetic()
    box = cube(k, mu)
    print("upper cube integral ceil", ceil(box))
    demand(
        box**9 * c**136 * Q(exponential(4 * (BUDGET + TIME * GROUND))[1], SCALE) < 1,
        "log trace",
    )
    print("log relative trace below", BUDGET, "at", TIME)
    results()


if __name__ == "__main__":
    main()
