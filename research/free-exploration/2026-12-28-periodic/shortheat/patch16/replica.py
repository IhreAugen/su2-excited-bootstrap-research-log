"""Differential check for the panel integrals. Eight nodes, external
labels 0,...,5. Fix columns 0 and 3 instead of 1 and 4. Integer matrices
carry every power of the quadrature denominator to the final division."""

from itertools import product
from fractions import Fraction as Q
from math import prod, ceil
from samples import Z, SPECS, PAIRS
from flint import arb, arb_mat, fmpz_mat, ctx
from ring import check, ceiling, orbit, tail

N, L = 8, 6
GRID = 1 << 25
D = N * N
ctx.prec = 224


def data(k, t, a, d):
    rows = (Z / "response" / f"case{k}.txt").read_text().splitlines()
    P = {}
    q = tail(t)
    check(q > 0 and (2 * t).exp() > 8, "tail")
    rem = [Q(ceiling(q * 10**24), 10**24) / r for r in (a, d)]
    for row in rows:
        *keys, m, C, B, X = map(int, row.split())
        for s in orbit(tuple(keys)):
            high = Q(C + X, 2 * 10**17) / a, Q(B, 10**17) / d
            if max(s) >= L:
                for i in range(2):
                    rem[i] += high[i] * prod(j + 1 for j in s)
            else:
                check(s not in P, "overlap")
                P[s] = high
    ref = (0, 0, 0, 0)
    P[ref] = tuple(x + y for x, y in zip(rem, P[ref], strict=True))
    print("constant inflations ceil x1e9", *(ceil(v * 10**9) for v in rem))
    return {
        "A": {s: u for s, (u, h) in P.items()},
        "B": {s: max(v) for s, v in P.items()},
        "T": {s: u for s, (u, h) in P.items() if (s[0] + s[3]) % 2 == 0},
    }


def nodes(P):
    check(2 * N - 1 >= 3 * (L - 1), "degree")
    t = [arb.pi() * (k + 1) / (N + 1) for k in range(N)]
    wt = [ceiling(GRID * 2 * y.sin() ** 2 / (N + 1)) for y in t]
    H = arb_mat([[((k + 1) * x).sin() / x.sin() for k in range(L)] for x in t])

    def conv(t):
        return arb(t.numerator) / t.denominator

    v = [conv(P.get(s, Q(0))) for s in product(range(L), repeat=4)]
    for _ in range(4):
        v = (H * arb_mat(L, len(v) // L, v)).transpose().entries()
    val = [ceiling(abs(x) * GRID) for x in v]
    W = [wt[i] * wt[j] for i, j in product(range(N), repeat=2)]
    kernel = [[val[i * D + (j % N) * N + j // N] for j in range(D)] for i in range(D)]

    def flip(i):
        return (i % N) * N + i // N

    for i in range(D):
        check(W[i] == W[D - 1 - i] == W[flip(i)], "symmetric weights")
        for j in range(D):
            check(
                kernel[i][j]
                == kernel[j][i]
                == kernel[D - 1 - i][D - 1 - j]
                == kernel[flip(i)][flip(j)],
                "kernel",
            )
    return W, kernel


def sums(W, S, Y, N=N, GRID=GRID):
    D = N * N
    M = fmpz_mat(S)
    U = fmpz_mat(Y)
    paths = []
    V = range(D)
    for i, j in product(V, repeat=2):
        paths.append((i, j, i // N * N + j // N, (i % N) * N + j % N))

    # Exchange the two rows within every pair, invert all signs, exchange sheets.
    def swap(k):
        return k % N * N + k // N

    value = 0
    count = 0
    for a, b, q, h in paths:
        if a > b:
            continue
        orb = {(a, b), (b, a), (swap(a), swap(b)), (swap(b), swap(a))}
        orb.update({(D - 1 - x, D - 1 - y) for x, y in orb})
        if (a, b) != min(orb):
            continue
        count += len(orb)
        z = fmpz_mat(D, 1, [W[r] * S[r][a] * S[r][b] for r in V])
        g = (M * z).entries()
        g = [int(w * u) for w, u in zip(W, g, strict=True)]
        cap = fmpz_mat([[g[s] * S[j][s] for j in V] for s in V])
        G = (M * cap).entries()
        c0 = [W[k] * S[a][k] for k in V]
        c1 = [W[k] * S[b][k] for k in V]
        data = [None] * D**2
        for c, d, k, other in paths:
            data[k * D + other] = c0[c] * c1[d] * S[c][d]
        H = (U * fmpz_mat(D, D, data) * U.transpose()).entries()
        left = [W[i] * G[i * D + j] * W[j] for i, j, _, _ in paths]
        v = sum(
            left[i * D + j] * Y[q][k] * Y[h][other] * H[k * D + other]
            for i, j, k, other in paths
        )
        value += int(v) * W[a] * W[b] * len(orb)
    check(count == D * D, "orbits")
    return Q(value, GRID**28)


def run(points=SPECS):
    for k, x, p, d in points:
        tables = data(k, arb(x) / 100, Q(p, 100000), Q(d, 100000))
        K = {other: nodes(t) for other, t in tables.items()}
        print("time x10", k, "N", N, "largest label", L - 1, "grid", GRID, flush=True)
        for word in PAIRS:
            (w, s), (r, y) = [K[t] for t in word]
            check(r == w, "quadrature")
            result = sums(w, s, y)
            check(result > 0, "positive sum")
            print(word, "ceil x1e9", ceil(10**9 * result), flush=True)
    print("PASS exact integer transfer from columns 0,3")


if __name__ == "__main__":
    run()
