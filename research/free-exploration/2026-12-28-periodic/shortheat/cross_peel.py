"""Independent elimination, moment and cube checks at t=9/8.
Uses reverse deletion witnesses, symmetric moments, and a square transfer.
"""

from flint import arb, fmpz_mat, ctx
from string import ascii_letters
from itertools import combinations_with_replacement
from math import factorial

ctx.prec = 256
S = 10**18
R = arb(17) / 27
T = arb(9) / 8


def require(ok, *why):
    if not ok:
        raise ValueError(why)


# Face and pivot codes, in deletion order. No greedy search is used here.
WITNESS = [
    (16, "iRhQAPzOyNxMwLvKolCnkButsmjgfedcba", "0zXw1AYxVuSrPoMlZQHWNEJGDTKUROLIFC"),
    (20, "UVlFGoXYfIJr01iBCtDuvwxyzANQROLSPM", "FCINKQOLRWTZXU0DEGHJMPSVY1luwxozAr"),
    (20, "iRhQAPfOeNxMcLbKIHFECBzywvutsmjgda", "0zXw1ARqOnSrIhFeZWQNHEyvpmJgdTKULC"),
    (25, "UVlFGoXYfIJr01ituxwvAzyDCBLMPONSRQ", "FCINKQOLRWTZXU0dgSpm1yvJHEehrqnAzw"),
]


def peel():
    def neighbor(v, d):
        x, y, z = v // 9, (v // 3) % 3, v % 3
        return (
            (x + 1) % 2 * 9 + v % 9,
            9 * x + 3 * ((y + 1) % 3) + z,
            9 * x + 3 * y + (z + 1) % 3,
        )[d]

    def sides(n):
        i, j = ((0, 1), (0, 2), (1, 2))[n // 18]
        v = n % 18
        return {3 * v + i, 3 * v + j, 3 * neighbor(v, i) + j, 3 * neighbor(v, j) + i}

    code = ascii_letters + "01"
    a = b = 0
    for wt, p, e in WITNESS:
        require(len(p) == len(e) == len(set(p)) == len(set(e)) == 34, "distinct")
        seen = set()
        for f, l in reversed(list(zip(map(code.index, p), map(code.index, e)))):
            require(l in sides(f) and l not in seen, f, l)
            seen.update(sides(f))
            a += wt * (f < 36)
            b += wt * (l % 3 == 0)
    # Translation and interchange of long directions act transitively within each class.
    require(
        sum(w for w, *_ in WITNESS) == 81 and 3 * a == 68 * 81 and 3 * b == 34 * 81,
        "incidences",
    )
    print("PASS reverse deletion and orbit fractions", a, b)


def coefficients():
    # Direct binomial U_n(x) expansion by powers of x, with an independent offset.
    from math import comb

    rem = 81 * (-20 * T).exp() / (1 - arb(100) / 81 * (-19 * T / 4).exp())
    require(rem < arb("1.5e-8"), "heat remainder")
    mon = [arb("1.5e-8")] + [arb(0) for _ in range(7)]
    for j in range(8):
        a = (j + 1) * (-T * (j * (j + 2)) / 4).exp()
        for i in range(j // 2 + 1):
            mon[j - 2 * i] += a * (-1) ** i * comb(j - i, i) * 2 ** (j - 2 * i)
    k = [
        sum(mon[l] * comb(l, r) * (-1) ** (l - r) for l in range(r, 8))
        for r in range(8)
    ]
    require(min(k) > 0, "kernel coefficients")
    # Integrate I0 tilt against u^m by the expansion of (1+u)^j.
    z = (T / R) ** 2 / 8
    c = [
        sum(
            z**j
            / factorial(j) ** 2
            * sum(arb(comb(j, h)) / (h + m + 1) for h in range(m % 2, j + 1, 2))
            for j in range(15)
        )
        for m in range(8)
    ]
    tail = (2 * z) ** 15 / factorial(15) ** 2 / (1 - 2 * z / 16**2)
    require(tail < arb("1e-24"), "tilt remainder")
    for j in range(0, 8, 2):
        c[j] += arb("1e-24") / (j + 1)
    mass = c[0]
    mu = [(1 - R) * ((j + 1) % 2) / (j + 1) + R * c[j] / mass for j in range(8)]
    require(min(mu) > 0, "moments")
    return k, mu, mass


def weights(k, mu):
    from math import comb

    # 32 nodes per vertex, one more than necessary.
    n = 32

    def ceil(x):
        return int((S * x).upper().ceil().unique_fmpz())

    x = [(arb.pi() * (j + 1) / (n + 1)).cos() for j in range(n)]
    w = [ceil(2 * (1 - y * y) / (n + 1)) for y in x]

    def entry(a, b):
        delta = a * a - b * b
        g = 1 - (a * a + b * b) / 2 - delta * delta / 8
        y = (1 - a * a) * (1 - b * b)
        e = [mu[j] * y ** (j // 2) * (1 if j % 2 == 0 else g) for j in range(8)]
        h = sum(
            k[d] * sum(comb(d, j) * (1 + a * b) ** (d - j) * e[j] for j in range(d + 1))
            for d in range(8)
        )
        require(h > 0, "bond")
        return ceil(h * h)

    D = [[entry(a, b) for b in x] for a in x]
    return w, D


def transfer(w, D):
    # Opposite vertices of a square form one unordered pair. Its multiplicity
    # is in the square weight. The axial links are averaged over its two orders.
    ids = list(combinations_with_replacement(range(len(w)), 2))
    u = [w[i] * w[j] * (1 if i == j else 2) for i, j in ids]
    square = fmpz_mat(
        [
            [a * b * D[i][j] * D[i][l] * D[k][j] * D[k][l] for b, (j, l) in zip(u, ids)]
            for a, (i, k) in zip(u, ids)
        ]
    )
    link = fmpz_mat(
        [[D[i][j] * D[k][l] + D[i][l] * D[k][j] for j, l in ids] for i, k in ids]
    )
    a = square * link
    total = sum(a[i, j] * a[j, i] for i in range(len(ids)) for j in range(len(ids)))
    return arb(total) / (4 * S**20)


def main():
    peel()
    k, mu, c = coefficients()
    w, D = weights(k, mu)
    z = transfer(w, D)
    bound = 9 * z.log() / 4 + 34 * c.log() - arb("4.47") * T
    print("cube", z.str(17), "relative log", bound.str(17))
    require(bound < arb("25.28"), "thermal bound")
    for s, e, M in [
        (5, "9.5", 2100),
        ("5.25", "8.92", 1130),
        ("5.5", "8.41", 650),
        ("5.75", "7.96", 400),
        ("5.85", "7.79", 332),
        (6, "7.55", 257),
    ]:
        p = arb(s) / T
        val = (
            p * arb("25.28")
            - p * p.log()
            + (p - 1) * ((p - 1).log() - arb(M * 10**12).log())
        )
        tail = arb("25.28") - (arb(s) - T) * arb(e)
        require(max(val, tail) < -5 * arb(10).log(), "rank and energy", s)
        print(s, tail.exp().str(12), val.exp().str(12))
    print("PASS each energy and rank cutoff")


if __name__ == "__main__":
    main()
