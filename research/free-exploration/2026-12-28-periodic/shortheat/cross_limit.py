"""Independent lower envelope from charge-first enumeration, Haar
quadrature and secants of a convex function. No thermal table is input.
"""

import sys
from itertools import product, combinations
from pathlib import Path
from math import prod
from flint import arb, arb_mat, ctx, fmpq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "eighth"))
from rebuild_wave import recover, require

ctx.prec = 192


def test_vector():
    _, N, H, W = recover("A", 0, 8)[0]
    v = (0, 1000000, 1503248, 1877537, 2205851, 2531968, 2779242, 2861691, 2512584)

    def q(M):
        return sum(M[i, j] * v[i] * v[j] for i, j in M)

    g = q(N)
    require(g > 0 and sum(N[i, 0] * v[i] for i in range(9)) == 0, "test vector")
    a, w = arb(q(H) / g), arb(q(W) / g)
    require(arb("4.518") + a - w > arb("0.99"), "time")
    print("kinetic and magnetic", a.str(15), w.str(15))
    return a, w


def images(c):
    return {
        tuple(c[(i + d * k) % 4] for k in range(4)) for i in range(4) for d in (-1, 1)
    }


def admissible(c, n):
    for i, k in enumerate(c):
        a, b = n[i], n[(i + 1) % 4]
        if (k + a + b) % 2 or k > a + b or k < abs(a - b):
            return False
    return True


def strength(c, n, m):
    d = [a - b for a, b in zip(m, n)]
    if any(abs(t) != 1 for t in d):
        return 0
    z = fmpq(1, 1024)
    for i, s in enumerate(d):
        j = (i + 1) % 4
        a, b, k = n[i] + 1, n[j] + 1, c[i] + 1
        y = (a + b + s) ** 2 - k * k if d[j] == s else k * k - (a - b + s) ** 2
        require(y >= 0, "factor")
        z *= fmpq(y, a * (m[i] + 1))
    return z


def one(c, ns):
    n = len(ns)
    h = [sum((x + 1) ** 2 - 1 for x in s) for s in ns]
    edges = {}
    for i, j in combinations(range(n), 2):
        w = strength(c, ns[i], ns[j])
        if w:
            edges[i, j] = w
    tag = list(range(n))
    for i, j in sorted(
        edges, key=lambda ij: (h[ij[0]] + h[ij[1]], -edges[ij], ij[1], ij[0])
    ):
        a, b = tag[i], tag[j]
        if a != b and sum({tag[x], tag[y]} == {a, b} for x, y in edges) == 1:
            tag = [a if t == b else t for t in tag]
    adj = arb_mat(n, n)
    comp = 0
    for (i, j), w in edges.items():
        if tag[i] == tag[j]:
            adj[i, j] = adj[j, i] = arb(w).sqrt()
            comp += 1
    require(comp == n - len(set(tag)), "induced forest")
    return [arb(x) / 4 for x in h], adj, comp


def enumerate_blocks():
    table = {}
    for c in product(range(5), repeat=4):
        if c != min(images(c)):
            continue
        ns = [n for n in product(range(3), repeat=4) if admissible(c, n)]
        if ns:
            table[c] = one(c, ns)
    print(
        "trees",
        len(table),
        sum(len(h) for h, _, _ in table.values()),
        sum(e for _, _, e in table.values()),
        sum(len(images(c)) for c in table),
    )
    return table


def quadrature():
    # x=Tr(U), normalized semicircle law. Four marginal axes.
    theta = [j * arb.pi() / 8 for j in range(1, 8)]
    weights = [u.sin() ** 2 / 4 for u in theta]
    x = [2 * u.cos() for u in theta]

    def chars(a):
        return [1, a, a * a - 1, a**3 - 2 * a, a**4 - 3 * a * a + 1]

    return arb_mat([chars(t) for t in x]), [prod(t) for t in product(weights, repeat=4)]


def function(a, w, table, rule, t, z):
    v = {}
    for c, (H, L, _) in table.items():

        def kernel(k):
            m = (z * k) * L
            for i, h in enumerate(H):
                m[i, i] = -t * h
            exp = m.exp()
            return sum(exp[i, i] for i in range(len(H)))

        u = (3 * sum((-t * h).exp() for h in H) + 4 * kernel(2) + kernel(4)) / 8
        for b in images(c):
            v[b] = u
    chi, weight = rule
    data = [v.get(b, 0) for b in product(range(5), repeat=4)]
    for _ in range(4):
        data = (chi * arb_mat(5, len(data) // 5, data)).transpose().entries()
    integral = sum(d**3 * p for d, p in zip(data, weight, strict=True))
    return integral.log() * 9 / 2 + a * t - w * z + 6 * (w - a - arb("4.518"))


def main():
    args = test_vector() + (enumerate_blocks(), quadrature())
    d = arb(1) / 10**7
    for x, y, p, q in [(2262, 1860, 0, 151), (2546, 1992, 150, -208)]:
        t, z = arb(x) / 1000, arb(y) / 1000
        f = function(*args, t, z)
        grads = []
        for u, v in [(d, 0), (0, d)]:
            left = (f - function(*args, t - u, z - v)) / d
            right = (function(*args, t + u, z + v) - f) / d
            require(left < right, "convexity")
            grads.append((left, right))
        c = f - t * grads[0][1] - z * grads[1][1]
        require(
            grads[0][0] > arb(p) / 100 and grads[1][0] > 0 and c > arb(q) / 100,
            "tangent",
        )
        print(
            "point",
            x,
            y,
            "secants",
            *(v.str(12) for g in grads for v in g),
            "intercept >",
            c.str(12),
        )
    require(9 * arb("1.51").exp() / (arb("4.5").exp() + 9) > arb("0.4"), "winding")
    require(
        arb("0.4") * arb("0.99").exp() > 1
        and 4 * arb("0.7") ** 3 > arb("1.04") ** 2
        and (-arb(10) / 3).exp() < arb("0.04"),
        "early test",
    )
    print("PASS secants and obstruction at all auxiliary times")


if __name__ == "__main__":
    main()
