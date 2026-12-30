"""Exact closed-surface estimate. Only the box geometry, shifted heat upper
polynomial, fixed-point arithmetic and the 31-point rule come from peel.py.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement as multisets
from math import ceil, comb, factorial, isqrt, prod
from peel import (
    RHO,
    TIME,
    UNIT,
    GROUND,
    SCALE,
    SITES,
    advance,
    demand,
    exponential,
    heat,
    nodes,
    up,
    mul,
)

POWER = 1 / RHO
CELLS = 128
ANGLE = 10**7


def spectrum():
    """Kernel of the plaquette boundary map over F_2, enumerated in Gray order."""
    rows = {}
    basis = []
    count = 0
    for a, b in combinations(range(3), 2):
        for v in SITES:
            s = {(v, a), (v, b), (advance(v, a), b), (advance(v, b), a)}
            w = 1 << count
            count += 1
            while s:
                k = min(s)
                if k not in rows:
                    rows[k] = w, s
                    break
                m, u = rows[k]
                w ^= m
                s = s ^ u
            if not s:
                basis.append(w)
    demand(count == 54 and len(rows) == 34 and len(basis) == 20, "surface kernel")
    out = Counter([0])
    w = 0
    for j in range(1, 1 << len(basis)):
        w ^= basis[(j & -j).bit_length() - 1]
        out[w.bit_count()] += 1
    demand(out[0] == 1 and sum(out.values()) == 2**20, "weights")
    print("area:count", " ".join(f"{j}:{out[j]}" for j in sorted(out)))
    return dict(sorted(out.items()))


def ipower_ceil(num, den, n):
    # Smallest nonnegative k with k^n den >= num
    demand(den > 0 and num >= 0 and n > 0, "positive root")
    if not num:
        return 0
    x = (num - 1) // den
    a = 1 << ((x.bit_length() + n - 1) // n)
    while True:
        b = ((n - 1) * a + x // a ** (n - 1)) // n
        if b >= a:
            a += 1
            demand((a - 1) ** n * den < num <= a**n * den, "root certificate")
            return a
        a = b


def series(odd):
    # f(y)=cosh(t sqrt(y))-1 or sinh(t sqrt(y))/(t sqrt(y))-1
    f = [TIME ** (2 * j) / factorial(2 * j + odd) for j in range(7)]
    f[0] = Q(0)
    tail = TIME**14 / factorial(14 + odd) / (1 - TIME**2 / ((16 + odd) * (15 + odd)))
    f[-1] += tail
    demand(sum(f) < 1, "Taylor argument")
    power = [Q(1)]
    degree = 8
    poly = [Q(0)] * (6 * degree + 1)
    k = Q(1)
    for j in range(degree + 1):
        for i, b in enumerate(power):
            poly[i] += k * b
        nxt = [Q(0)] * (len(power) + 6)
        for i, b in enumerate(power):
            for idx, c in enumerate(f):
                nxt[i + idx] += b * c
        power = nxt
        k *= (POWER - j) / (j + 1)
    return poly


def moments(odd):
    # Gamma functions are not needed. Factor out t^p M_delta in the odd case.
    poly = series(odd)
    delta = odd * POWER / 2
    norm = Q(1)
    if odd:
        idx = 80
        m = Q(comb(2 * idx, idx), 4**idx)
        mnext = m * Q(2 * idx + 1, 2 * idx + 2)
        top = TIME**54 * m**7 * mnext**27
        norm = Q(ipower_ceil(top.numerator * UNIT**34, top.denominator, 34), UNIT)
        norm *= prod((delta + i + 1) / (delta + i + Q(1, 2)) for i in range(idx))
    # The recurrence computes M_(delta+i)/M_delta for all i.
    c = norm
    weights = []
    for i, v in enumerate(poly):
        weights.append(v * c)
        c *= (delta + i + Q(1, 2)) / (delta + i + 1)
    terms = [
        sum(x / (delta + i + 1 + j) for i, x in enumerate(weights)) for j in range(8)
    ]
    mu = [
        sum(comb(k, j) * (-1) ** (k - j) * 2**j * terms[j] for j in range(k + 1))
        for k in range(8)
    ]
    demand(min(mu) > 0, "radial moments")
    caps = [ceil(x * UNIT) for x in mu]
    print("moments", odd, *caps)
    return caps


def mixture(even):
    a = [
        (1 - RHO) * (1 - j % 2) / (j + 1) + RHO * Q(v, even[0])
        for j, v in enumerate(even)
    ]
    return [ceil(v * UNIT) for v in a]


def coefficients(k, m):
    return {
        (i, j): c * comb(n, j) * m[j]
        for n, c in enumerate(k)
        for j in range(n + 1)
        for i in (n - j,)
    }


def monotone(e, o):
    # Check both derivative numerators after A=s+D. Factor out A or s.
    for sign in [1, -1]:
        d = defaultdict(int)
        for (i, j), a in o.items():
            for (p, q), b in e.items():
                d[i + p, j + q] += a * b * ((j - q) if sign == 1 else (p - i))
        shifted = defaultdict(int)
        for (r, n), a in d.items():
            for m in range(r + 1):
                shifted[m, n + r - m] += comb(r, m) * a
        demand(min(shifted.values()) >= 0, "monotonicity")
        print(
            "derivative positive coefficients",
            sign,
            sum(v > 0 for v in shifted.values()),
        )


def angles(i, j, N):
    # Partitions of q=(x^2+y^2)/2, z=|xy|, both in [0,1].
    top = N * N - 2 * i * N + (j + 1) ** 2
    low = max(0, N * N - 2 * (i + 1) * N + j**2)
    if top < 0:
        return None
    # Lower bound for the average of (1-x^2)^2 and (1-y^2)^2.
    u = max(i, min(i + 1, N // 2))
    marker = max((N - i - 1) ** 2, (N - u) ** 2 + u * u - (j + 1) ** 2)
    return low, top, marker


def value(data, a, b):
    # UNIT^2 and bivariate ANGLE^7 denominators cancel from the quotient.
    return sum(t * a**i * b**j * ANGLE ** (7 - i - j) for (i, j), t in data.items())


def ratio(e, o, al, s):
    # On the diagonal A=s, verify also that the ratio is increasing along it.
    # If A_lower<s_upper, first replace s by min(A,s_upper).
    a = max(al, s)
    top = value(o, a, s)
    bottom = value(e, a, s)
    return ipower_ceil(top**17 * ANGLE**27, bottom**17, 27)


def diagonal(e, o):
    a = [sum(t for (i, j), t in o.items() if i + j == r) for r in range(8)]
    b = [sum(t for (i, j), t in e.items() if i + j == r) for r in range(8)]
    demand(all(a[j + 1] * b[j] >= a[j] * b[j + 1] for j in range(7)), "diagonal")


def raw(h, a, b, g, N):
    # H upper polynomial with g=(2-x^2-y^2)/2 for the odd powers.
    return sum(
        t * a**i * b ** (j // 2) * (g if j % 2 else 1) * N ** (7 - i - j)
        for (i, j), t in h.items()
    )


def slopes(j):
    return (
        Q(min(100, min(52 + 5 * j, 124 - 2 * j) if j <= 12 else max(70, 111 - j)), 100)
        * Q(3, 5) ** j
    )


def envelope(k, even, odd, mix, counts):
    e, o, h = [coefficients(k, p) for p in [even, odd, mix]]
    monotone(e, o)
    diagonal(e, o)
    N = CELLS
    demand(N % 2 == 0, "partition")
    # Scale intercepts by ANGLE^area * 100 * N^2.
    slopes_int = {a: int(slopes(a) * ANGLE**a * 100) for a in counts if a}
    off = {a: 0 for a in slopes_int}
    cells = 0
    for i in range(N):
        for j in range(i + 1):
            bounds = angles(i, j, N)
            if bounds is None:
                continue
            cells += 1
            low, top, mrk = bounds
            s = up(min((N - i) * ANGLE, isqrt(top * ANGLE**2) + 1), N)
            yp = ratio(e, o, ANGLE * (N + j) // N, s)
            ym = ratio(e, o, ANGLE * (N - 1 - j) // N, s)
            plus = raw(h, N + j, low, N - 1 - i, N)
            minus = raw(h, N - j, top, N - i, N)
            demand(0 < yp <= ym and plus > 0 and minus > 0, "interval")
            for a, w in slopes_int.items():
                risk = up((plus * yp**a + minus * ym**a) * 100 * N * N, plus + minus)
                off[a] = max(off[a], risk - mrk * w)
    A = 1 + sum(counts[a] * Q(z, 100 * N * N * ANGLE**a) for a, z in off.items())
    B = sum(counts[a] * slopes(a) for a in off)
    print("envelope cells", cells, "A B ceil x1e12", ceil(A * 10**12), ceil(B * 10**12))
    return A, B


def reduced_cube(k, m):
    # Odd powers now use g=1-(x^2+y^2)/2. Site degree before the marker is at most 48.
    xs, sq, w = nodes()

    def bond(i, j):
        a = UNIT + up(max(x * y for x in xs[i] for y in xs[j]), UNIT)
        p = mul(UNIT - sq[i][0], UNIT - sq[j][0])
        g = UNIT - (sq[i][0] + sq[j][0]) // 2
        xs1 = [UNIT]
        ys1 = [UNIT, g]
        for _ in range(7):
            xs1.append(mul(a, xs1[-1]))
        for _ in range(6):
            ys1.append(mul(p, ys1[-2]))
        return sum(
            mul(
                k[n],
                sum(
                    comb(n, j) * mul(xs1[n - j], mul(ys1[j], m[j]))
                    for j in range(n + 1)
                ),
            )
            for n in range(8)
        )

    r = range(31)
    mark = [(UNIT - u) ** 2 for u, v in sq]
    H = [[bond(i, j) for j in r] for i in r]
    D = [[v * v for v in row] for row in H]
    Y = [[v * t for v, t in zip(row, reversed(row))] for row in H]
    C = {}
    L = {}
    for i, j, k0 in multisets(r, 3):
        C[i, j, k0] = sum(a * b * c * d for a, b, c, d in zip(w, D[i], D[j], D[k0]))
    for i in r:
        for j, idx in multisets(r, 2):
            L[i, j, idx] = sum(
                a * b * c * d for a, b, c, d in zip(w, Y[i], D[j], D[idx])
            )
    bare = star = turn = 0
    for a, b, c, d in multisets(r, 4):
        wt = (
            24
            // prod(factorial(v) for v in Counter((a, b, c, d)).values())
            * w[a]
            * w[b]
            * w[c]
            * w[d]
        )
        row = wt * C[b, c, d] * C[a, c, d] * C[a, b, d] * C[a, b, c]
        bare += row
        star += row * (mark[a] + mark[b] + mark[c] + mark[d])
        turn += wt * (
            L[b, c, d] * L[a, c, d] * L[d, a, b] * L[c, a, b]
            + L[c, b, d] * L[d, a, c] * L[a, b, d] * L[b, a, c]
            + L[d, b, c] * L[c, a, d] * L[b, a, d] * L[a, b, c]
        )
    z = Q(bare, UNIT**32)
    marked = Q(star, 4 * UNIT**34)
    twisted = Q(turn, 3 * UNIT**32)
    print(
        "cube, marked, flipped ceil x1e10",
        *(ceil(v * 10**10) for v in [z, marked, twisted]),
    )
    return z, marked, twisted


def root(u):
    return Q(ipower_ceil(u.numerator * UNIT**2, u.denominator, 2), UNIT)


def main():
    k = heat()
    c = spectrum()
    even, odd = moments(0), moments(1)
    mix = mixture(even)
    a, b = envelope(k, even, odd, mix, c)
    z, f, v = reduced_cube(k, mix)
    y = root((z + v) / 2)
    x = root((z * y + v * root(v)) / 2)
    rel = (
        Q(even[0], UNIT) ** 34
        * x
        * y
        * (a * z + b * f)
        * Q(exponential(TIME * GROUND)[1], SCALE)
    )
    print("relative upper ceil", ceil(rel))
    budget = Q("21.16")
    demand(rel * Q(exponential(budget)[1], SCALE) < 1, "thermal bound")
    print("relative log below", budget)
    # Remove rank M starting at the vacuum.
    for a, b, r in [
        ("5", "8.44", 1030),
        ("5.25", "7.93", 593),
        ("5.5", "7.47", 365),
        ("5.75", "7.07", 237),
        ("5.85", "6.92", 202),
        ("6", "6.71", 161),
    ]:
        T, E, M = Q(a), Q(b), r * 10**10
        s = (T - TIME) * E - budget
        energy = Q(exponential(s)[1], SCALE)
        p = T / TIME
        u, v = p.numerator, p.denominator
        risk = (
            Q((u - v) ** (u - v) * v**v, u**u * M ** (u - v))
            * Q(SCALE, exponential(budget)[0]) ** u
        )
        demand(energy < Q("1e-5") and risk < Q("1e-5") ** v, ("heat", a))
        print("T", a, "energy", b, "ceil x1e12", ceil(energy * 10**12), "rank", M)
    for T, E in [(5, Q("8.43")), (6, Q("6.70"))]:
        d = (T - TIME) * E - budget
        demand(Q(exponential(d)[0], SCALE) > Q("1e-5"), "cutoff control")
    print("controls: 8.43 and 6.70 exceed the 1e-5 thermal budget")


if __name__ == "__main__":
    main()
