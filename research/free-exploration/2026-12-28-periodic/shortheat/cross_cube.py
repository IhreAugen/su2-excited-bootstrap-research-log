"""Independent cube contraction. Use 14 Haar nodes, an extra shell of
charges and exact matrices on two opposite edges of the cube.
"""

from argparse import ArgumentParser
from itertools import product, combinations_with_replacement
from math import prod
from flint import arb, arb_mat, fmpz_mat, ctx
from ring import HERE, check, ceiling, tail, generate
from surface import spectrum

GRID = 1 << 36
N = 14
L = 10
ctx.prec = 192


def rows(text):
    values = {}
    for r in text.splitlines():
        *t, n, x, y = map(int, r.split())
        for i in range(4):
            for step in (-1, 1):
                u = tuple(t[(i + step * k) % 4] for k in range(4))
                values[u] = (x, y)
    return values


def transform(data, t, kind):
    th = [arb.pi() * j / (N + 1) for j in range(1, N + 1)]
    weights = [ceiling(GRID * 2 * u.sin() ** 2 / (N + 1)) for u in th]
    chars = arb_mat([[((k + 1) * u).sin() / u.sin() for k in range(L)] for u in th])
    check(3 * (L - 1) <= 2 * N - 1, "degree")
    a = [data.get(s, (0, 0))[kind] for s in product(range(L), repeat=4)]
    for _ in range(4):
        a = (chars * arb_mat(L, len(a) // L, a)).transpose().entries()
    P = [ceiling(abs(y) * GRID / 10**17) for y in a]
    num = sum(
        prod(u) * v**3 for u, v in zip(product(weights, repeat=4), P, strict=True)
    )
    omitted = sum(
        prod(x + 1 for x in s) * v[kind] for s, v in data.items() if max(s) >= L
    )
    rem = tail(t) + arb(omitted) / 10**17
    norm = (arb(num) / GRID**7 + 2 * rem**3).root(3)
    return P, weights, rem, norm


def boundary(P, w):
    # Two opposite vertices b,c are fixed (diagonal), or b,C (link).
    Z = range(N)
    diagonal = {}
    edge = {}
    for b, c in product(Z, repeat=2):
        diagonal[b, c] = fmpz_mat(
            N, N, [w[x] * w[y] * P[((x * N + b) * N + y) * N + c] for x in Z for y in Z]
        )
        edge[b, c] = [P[((x * N + b) * N + c) * N + y] for x in Z for y in Z]
    return diagonal, edge


def contract(inputs):
    a, w, _, _ = inputs[0]
    b, v, _, _ = inputs[1]
    check(v == w, "nodes")
    (h0, e0), (h1, e1) = boundary(a, w), boundary(b, w)
    H = (h0, h1)
    E = (e0, e1)
    types = list(combinations_with_replacement(range(3), 3))
    result = [0] * len(types)
    # Reflection in the group centre sends i to N-1-i at all corners.
    # Require exact symmetry of the rounded samples before using it.
    check(a == a[::-1] and b == b[::-1] and w == w[::-1] and N % 2 == 0, "inversion")
    all_rows = range(N)
    for p, q, r, s in product(range(N // 2), all_rows, all_rows, all_rows):
        # p=b, q=c, r=B, s=C. The uncontracted opposite edges are xa and Ay.
        cache = {}

        def link(i, j):
            key = (i, j)
            if key not in cache:
                cache[key] = fmpz_mat(
                    N, N, [u * v for u, v in zip(E[i][q, r], E[j][p, s], strict=True)]
                )
            return cache[key]

        k = 2 * w[p] * w[q] * w[r] * w[s]
        for n, (i, j, l0) in enumerate(types):
            z = H[i == 2][p, q].transpose() * link(j == 2, l0 == 2)
            t = link(l0 >= 1, j >= 1) * H[i >= 1][s, r].transpose()
            result[n] += k * int(
                sum(x * y for x, y in zip(z.entries(), t.entries(), strict=True))
            )
    out = {}
    for code, value in zip(types, result, strict=True):
        l0, m = code.count(2), code.count(1)
        K = sum(code)
        high, low = arb(1), arb(1)
        for i, (_, _, err, norm) in enumerate(inputs):
            a = K if i else 6 - K
            high *= (norm + err) ** a
            low *= norm**a
        out[l0, m] = arb(value) / GRID**14 + high - low
    return out


def trace(data, t, u, price, counts, cap):
    inputs = [transform(data, t, j) for j in range(2)]
    B = contract(inputs)
    C = B[0, 0].root(24)
    S = B[3, 0].root(24)
    risk = []
    for (k, h), v in B.items():
        if (k, h) in ((0, 0), (3, 0)):
            continue
        n = 2 * k + h
        risk.append(v / C ** (24 - 4 * n) / S ** (4 * n))
    F = sum(n * C ** (54 - m) * S**m for m, n in counts.items())
    logvalue = F.log() + (price * (u - t) - arb("4.47") * u if u else -arb("4.47") * t)
    print(
        "target",
        u,
        "C S",
        C.str(12),
        S.str(12),
        "mixed ratio <",
        max(ceiling(10**8 * w) for w in risk),
        "x1e-8",
        "log",
        logvalue.str(12),
        "bound",
        logvalue.exp().str(13),
        flush=True,
    )
    check(len(risk) == 8 and all(x < 1 for x in risk), "mixed")

    check(logvalue.exp() < cap, "cap")
    return logvalue


def thermal():
    # Check the relative trace implications in logarithms.
    raw = (HERE.parent / "trace60/flux60.txt").read_text().splitlines()
    census = [tuple(map(int, r.split())) for r in raw]
    for a, b, M, s, p in [
        ("5", "6.68", 1337, 49, 52),
        ("5.25", "6.24", 710, 49, 49),
        ("5.5", "5.85", 409, 46, 49),
        ("5.75", "5.51", 251, 46, 48),
        ("5.85", "5.38", 210, 46, 46),
        ("6", "5.20", 164, 45, 46),
    ]:
        T, E = arb(a), arb(b)
        power = T * 2 / 3
        rank = 10**6 * M
        price = arb(142327).log()
        e = price - (T - arb("1.5")) * E
        r = (
            power * price
            - (power - 1) * arb(rank).log()
            + (power - 1) * (power - 1).log()
            - power * power.log()
        )
        check(e < arb("1e-5").log() and r < arb("1e-5").log(), a)
        if a in ("5", "6"):
            check(e + (T - arb("1.5")) / 100 > arb("1e-5").log(), "control")
        print("tail", a, e.exp().str(10), r.exp().str(10))
        for plus, cut in enumerate((s, p)):

            def cnt(n):
                return sum(
                    dim for q, _, f, dim in census if q < n and (not plus or f % 2 == 0)
                )

            check(cnt(cut - 1) < rank <= cnt(cut), a, cut)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate", action="store_true")
    args = parser.parse_args()
    counts = spectrum()
    for label, points in [
        (
            "tilted",
            [
                (0, "1.5", 142327),
                (5, "1.82", 5825),
                (6, "1.85", 3189),
                (10, "2", 563),
                (18, "2.4", 261),
                (50, "2.55", 51),
            ],
        ),
        (
            "fitted",
            [
                (5, "1.79", 5767),
                (6, "1.8175", 3148),
                (13, "2.095", 292),
                (16, "2.24", 241),
            ],
        ),
    ]:
        for u, time, cap in points:
            t = arb(time)
            lam = arb("1.023" if u == 50 else "1.06")
            z = u - lam * (u - t) if u else t
            price = (
                arb("4.469") * lam**2 - arb(1) / 400
                if u == 50
                else arb(54) * arb(".09459")
            )
            filename = HERE / ("charge112.txt" if u == 0 else f"{label}/{u}.txt")
            text = filename.read_text()
            if args.regenerate and label == "fitted":
                check(generate(t, z) == text, "table", u)
            v = trace(rows(text), t, u, price, counts, cap)
            if not u:
                check(v < arb("11.866"), "early")
    thermal()
    from cross_sector_heat import rank, shifts, evaluate

    rank()
    d = list(shifts())
    for plus, stop in [(False, 93), (True, 99)]:
        check(
            max(evaluate(x, j, plus, 13, 292) for j, x in enumerate(d)) == stop, "time"
        )
    print("PASS cubes, ranks, sectors and time caps")


if __name__ == "__main__":
    main()
