"""Check the all-even lower barrier using positive four-point Haar
quadrature on all eight independent vertices. Derivatives by secants.
"""

from itertools import product
from math import prod
from flint import arb
from cross_limit import test_vector, enumerate_blocks, images, require


def cube(table, t, z):
    P = {}
    for c, (h, M, _) in table.items():
        if max(c) > 2:
            continue

        def kernel(k):
            D = M * (k * z)
            for i, e in enumerate(h):
                D[i, i] = -t * e
            A = D.exp()
            return sum(A[i, i] for i in range(len(h)))

        value = (3 * kernel(0) + 12 * kernel(2) + kernel(4)) / 16
        for a in images(c):
            P[a] = value
    S = range(4)
    th = [(i + 1) * arb.pi() / 5 for i in S]
    W = [2 * u.sin() ** 2 / 5 for u in th]
    chars = [[((k + 1) * u).sin() / u.sin() for k in range(3)] for u in th]
    f = {
        s: sum(
            v * prod(chars[i][b] for i, b in zip(s, c, strict=True))
            for c, v in P.items()
        )
        for s in product(S, repeat=4)
    }
    # Two parallel squares 0123 and 4567. Contract their four side faces.
    weights = {s: prod(W[i] for i in s) for s in product(S, repeat=4)}
    g = arb(0)
    for top, r in weights.items():
        subtotal = arb(0)
        a, b, c, d = top
        for bottom, q in weights.items():
            i, j, k, l0 = bottom
            subtotal += (
                q
                * f[bottom]
                * f[a, b, j, i]
                * f[b, c, k, j]
                * f[c, d, l0, k]
                * f[d, a, i, l0]
            )
        g += r * f[top] * subtotal
    require(g > 0, "positive moment")
    return g.log() * 9 / 4


def main():
    h, w = test_vector()
    B = enumerate_blocks()
    alpha = h + arb("4.518") - w

    def phi(t, z):
        return cube(B, t, z) + h * t - w * z - 6 * alpha

    delta = arb(1) / 10**7
    for r, s, k, b in [(2154, 2064, 0, -747), (2435, 2215, 1500, -4153)]:
        t = arb(r) / 1000
        z = arb(s) / 1000
        v = phi(t, z)
        a = (v - phi(t - delta, z)) / delta
        d = (v - phi(t, z - delta)) / delta
        c = (
            v
            - t * (phi(t + delta, z) - v) / delta
            - z * (phi(t, z + delta) - v) / delta
        )
        require(a > arb(k) / 1000 and d > 0 and c > arb(b) / 1000, "slopes")
        print("lower secants and intercept", r, s, a.str(10), d.str(10), c.str(10))
    t = arb("2.27")
    for m, y in [(9, 3 * t / 2), (6, 9 * t / 4)]:
        require(y >= 2 and (y * (m - 1) / (m - 1 + y)).exp() > m, "winding")
    y = (-3 * t / 4).exp()
    a = 9 * y**2 + 12 * y**3
    require((a / (1 + a)).log() - arb(".747") > -arb("2.06"), "early")
    # Concavity test at the actual endpoints, without the 8.15 rational.
    c = (arb("4.153") - arb("2.06")).exp()
    require(9 > c and 9 + 12 * y > c * (1 + a), "late")
    require(
        -arb("2.06") + 6 * alpha > 0
        and -arb("2.06") - arb(".72") * alpha + 2 * arb("4.16829") / 3 > 0,
        "target",
    )
    print("PASS direct cube and all auxiliary times")


if __name__ == "__main__":
    main()
