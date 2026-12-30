"""Cross-check via dual Ising surfaces, gamma integrals and square transfers.
The second shifted heat upper polynomial is the one from cross_peel.py.
"""

from collections import Counter
from itertools import combinations_with_replacement
from math import comb, factorial
from flint import arb, ctx, fmpq, fmpq_poly, fmpz_mat
from cross_peel import coefficients, require

ctx.prec = 320
R = arb(17) / 27
TIME = arb(9) / 8
UNIT = 10**17


def upper(x):
    return int((x * UNIT).upper().ceil().unique_fmpz())


def dual():
    # Choose a base spin and three axial holonomies; count domain walls.
    all_links = []
    for h, n in [(9, 2), (3, 3), (1, 3)]:
        plus = [j for j in range(18) if j // h % n != n - 1]
        neg = [j for j in range(18) if j not in plus]
        all_links.append((h, n, sum(1 << v for v in plus), sum(1 << v for v in neg)))
    out = Counter()
    for s in range(0, 1 << 18, 2):
        areas = [0]
        for h, n, bulk, wrap in all_links:
            m = ((s ^ s >> h) & bulk).bit_count()
            n0 = ((s ^ (s << (h * (n - 1)))) & wrap).bit_count()
            n1 = 18 // n - n0
            areas = [j + m + a for j in areas for a in (n0, n1)]
        out.update(areas)
    require(out[0] == 1 and sum(out.values()) == 2**20, "dual count")
    print("area:count", " ".join(f"{a}:{out[a]}" for a in sorted(out)))
    return out


def angular(kind):
    # A nearby upper polynomial: use degree ten of the binomial instead of eight.
    t = fmpq(9, 8)
    f = fmpq_poly([0] + [t ** (2 * k) / factorial(2 * k + kind) for k in range(1, 8)])
    f[7] += 2 * t**16 / factorial(16 + kind)
    require(f(1) < 1, "argument")
    v = fmpq(1)
    p = fmpq_poly([1])
    for j in range(1, 11):
        v *= (fmpq(27, 17) - j + 1) / j
        p += v * f**j
    # Averaging y^a over the angle and powers of 2r-1 via the beta function.
    shift = kind * arb(27) / 34
    w = []
    for j, d in enumerate(p):
        a = j + shift
        w.append(
            arb(d)
            * TIME ** (2 * shift)
            * (a + arb(1) / 2).gamma()
            / (arb.pi().sqrt() * (1 + a).gamma())
        )
    moments = []
    for j in range(8):
        m = 0
        for idx, d in enumerate(w):
            a = idx + shift
            # (2r-1)^j = (r-(1-r))^j
            beta = (
                sum(
                    (-1) ** (j - d0)
                    * comb(j, d0)
                    * (a + d0 + 1).gamma()
                    * factorial(j - d0)
                    for d0 in range(j + 1)
                )
                / (a + j + 2).gamma()
            )
            m += d * beta
        moments.append(upper(m))
    require(min(moments) > 0, "angular")
    print("moment ceilings", kind, *moments)
    return moments


def poly(k, m):
    return {
        (n - i, i): comb(n, i) * a * m[i] for n, a in enumerate(k) for i in range(n + 1)
    }


def test_ratio(e, o):
    # Build F(D+s,s) first, then differentiate at fixed A or s.
    def transform(c):
        return {
            (n - j, j): sum(comb(n - i, n - j) * c[n - i, i] for i in range(j + 1))
            for n in range(8)
            for j in range(n + 1)
        }

    a, b = transform(e), transform(o)
    for i in range(2):
        r = Counter()
        for (p, q), x in a.items():
            for (idx, m), y in b.items():
                if p + idx:
                    r[idx + p - 1, m + q] += x * y * (p - idx)
                if i and m + q:
                    r[idx + p, m + q - 1] += x * y * (m - q)
        require(all(v >= 0 for v in r.values()), "D+s derivative", i)
    require(
        all(a[0, j] * b[0, j + 1] >= a[0, j + 1] * b[0, j] for j in range(7)),
        "boundary",
    )


def mark(c, e, o, h):
    # Independent intervals for |xy| and 1-(x^2+y^2)/2. Use dyadic grid and Arb.
    n = 256
    cut = {j: arb(0) for j in c if j}
    slope = {
        j: (arb(3) / 5) ** j
        * min(100, 52 + 5 * j, 124 - 2 * j if j <= 12 else max(70, 111 - j))
        / 100
        for j in cut
    }

    def odds(x, w):
        z = max(x, w)

        def ev(data):
            return sum(v * z**i * w**j for (i, j), v in data.items())

        return (arb(ev(o)) / ev(e)) ** R

    def ev(z, u, g):
        return sum(
            v * z**i * u ** (j // 2) * (g if j % 2 else 1) for (i, j), v in h.items()
        )

    cells = 0
    for a in range(1, n + 1):
        for b in range(n - a + 1):
            vh = 2 * n * a - n * n + (b + 1) ** 2
            if vh < 0:
                continue
            vl = max(0, 2 * n * (a - 1) - n * n + b * b)
            cells += 1
            # upper sqrt rounded on a rational mesh
            r = min(a * UNIT, int((arb(vh).sqrt() * UNIT).upper().ceil().unique_fmpz()))
            s = arb(r) / (n * UNIT)
            plus = odds(arb(n + b) / n, s)
            minus = odds(arb(n - b - 1) / n, s)
            f = ev(arb(n + b) / n, arb(vl) / n**2, arb(a - 1) / n)
            g = ev(arb(n - b) / n, arb(vh) / n**2, arb(a) / n)
            require(
                f > 0 and g > 0 and (r == 0 or r == (n + b) * UNIT or minus >= plus),
                "site",
                a,
                b,
            )
            # Sum of squares for the two endpoint markers: use the square
            # of their mean and a lower bound on their difference.
            h0 = max(0, (n - a) ** 2 - (b + 1) ** 2)
            m = arb((a - 1) ** 2 + h0) / n**2
            for j in cut:
                v = (f * plus**j + g * minus**j) / (f + g) - m * slope[j]
                cut[j] = max(cut[j], v.upper())
    A = 1 + sum(c[j] * cut[j] for j in cut)
    B = sum(c[j] * slope[j] for j in cut)
    print("mark", cells, A.str(15), B.str(15))
    return A, B


def prepare():
    c = dual()
    k0, _, _ = coefficients()
    k = list(map(upper, k0))
    e, o = angular(0), angular(1)
    m = [
        upper((1 - R) * int(not (j % 2)) / (j + 1) + R * v / e[0])
        for j, v in enumerate(e)
    ]
    pe, po, ph = [poly(k, t) for t in (e, o, m)]
    test_ratio(pe, po)
    A, B = mark(c, pe, po, ph)
    return ph, arb(e[0]) / UNIT, A, B


def boxes(h):
    n = 32
    x = [(arb.pi() * j / (n + 1)).cos() for j in range(1, n + 1)]
    t = [1 - a * a for a in x]
    w = [upper(2 * z / (n + 1)) for z in t]
    mark = [upper(z * z) for z in t]

    def kernel(i, j):
        z = 1 + x[i] * x[j]
        v = t[i] * t[j]
        d = (t[i] + t[j]) / 2
        return (
            sum(
                p * z**idx * v ** (m // 2) * (d if m % 2 else 1)
                for (idx, m), p in h.items()
            )
            / UNIT**2
        )

    r = range(n)
    H = [[kernel(i, j) for j in r] for i in r]
    D = [[upper(a * a) for a in row] for row in H]
    Y = [[upper(a * b) for a, b in zip(row, reversed(row))] for row in H]
    ids = list(combinations_with_replacement(r, 2))
    u = [w[i] * w[j] * (1 if i == j else 2) for i, j in ids]
    m = [mark[i] + mark[j] for i, j in ids]
    square = fmpz_mat(
        [
            [
                a * b * D[i][j] * D[i][idx] * D[k][j] * D[k][idx]
                for b, (j, idx) in zip(u, ids)
            ]
            for a, (i, k) in zip(u, ids)
        ]
    )

    def contract(J, with_mark):
        link = fmpz_mat(
            [
                [J[i][j] * J[k][idx] + J[i][idx] * J[k][j] for j, idx in ids]
                for i, k in ids
            ]
        )
        a = square * link
        row = [sum(a[i, j] * a[j, i] for j in range(len(ids))) for i in range(len(ids))]
        if not with_mark:
            return arb(sum(row)) / (4 * UNIT**20)
        return arb(sum(row)) / (4 * UNIT**20), arb(
            sum(y * z for y, z in zip(row, m))
        ) / (8 * UNIT**21)

    z, f = contract(D, True)
    v = contract(Y, False)
    print("cube, mark and flip", *(c.str(15) for c in (z, f, v)))
    return z, f, v


def main():
    h, c, a, b = prepare()
    z, f, v = boxes(h)
    layer = ((z + v) / 2).sqrt()
    last = ((layer * z + v * v.sqrt()) / 2).sqrt()
    total = 34 * c.log() + (layer * last * (a * z + b * f)).log() - TIME * arb("4.47")
    print("upper log", total.str(15))
    require(total < arb("21.16"), "log trace")
    for s, e, j in [
        (5, "8.44", 1030),
        ("5.25", "7.93", 593),
        ("5.5", "7.47", 365),
        ("5.75", "7.07", 237),
        ("5.85", "6.92", 202),
        (6, "6.71", 161),
    ]:
        p = arb(s) / TIME
        rank = (
            p * arb("21.16") + (p - 1) * ((p - 1) / arb(j * 10**10)).log() - p * p.log()
        )
        risk = arb("21.16") - (arb(s) - TIME) * arb(e)
        require(max(rank, risk) < -5 * arb(10).log(), "heat", s)
        print(s, risk.exp().str(12), rank.exp().str(12))
    print("PASS dual surfaces, marked transfers, energy and rank")


if __name__ == "__main__":
    main()
