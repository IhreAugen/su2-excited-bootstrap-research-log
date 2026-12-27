"""Finite gauge test of the reflected insertion. A 4 x 2 spatial Z2 torus, two time slices."""

from math import prod
from fractions import Fraction as Q
from collections import Counter


def require(condition):
    if not condition:
        raise ArithmeticError("reflection check")


def bit(x, i):
    return x >> i & 1


def spatial():
    # The cross section is itself a 2 by 2 torus in (y,time). Half-electric kernel (3,1).
    # The first four edges are tangent in y, the last four in time.
    def gauge(g):
        return sum(
            (bit(g, j) ^ bit(g, j ^ a)) << (j + shift)
            for a, shift in [(1, 0), (2, 4)]
            for j in range(4)
        )

    flips = [gauge(g) for g in range(16)]
    reps = sorted({min(i ^ u for u in flips) for i in range(256)})
    require(len(reps) == 32 and len(set(flips)) == 8)

    def between(i):
        return sum(
            prod((2, 1)[bit(i ^ u, j)] * (10, 6)[bit(i ^ u, j + 4)] for j in range(4)) for u in flips
        )

    c = [between(i) for i in range(256)]

    def internal(i, mode):
        # Matrix element of A O A for the two y-links just before and after one time bond.
        turn = bit(i, 4) ^ bit(i, 5)
        other = bit(i, 6) ^ bit(i, 7)
        a = i & 3
        b = ((i >> 2) & 3) ^ (3 * turn)

        def half(p, q):
            return prod((3, 1)[bit(p ^ q, j)] for j in range(2))

        def column(q):
            if mode == 0:
                return q, 1
            # O = X_0 (1+Z_0 Z_1)/2. The adjoint selects the opposite parity.
            return q ^ 1, int(q.bit_count() % 2 == int(mode < 0))

        def kernel(q):
            r, u = column(q)
            return half(a, r) * u * half(q, b)

        return sum(kernel(q) for q in range(4)) * prod(
            (10, 6)[bit(i, j) ^ bit(i, j + 2) ^ other] for j in range(2)
        )

    w = [[internal(i, mode) for i in reps] for mode in (0, 1, -1)]
    for mode in (0, 1, -1):
        require(all(internal(i, mode) == internal(i ^ u, mode) for i in reps for u in flips))
    out = [0] * 4
    for a, x in enumerate(reps):
        for b, y in enumerate(reps):
            edge = w[0][a] * w[0][b]
            identity, op, adj = (
                sum(c[x ^ z] * v * c[y ^ z] for z, v in zip(reps, row, strict=True)) for row in w
            )
            for j, term in enumerate((identity**2, identity * op, op**2, op * adj)):
                out[j] += edge * term
    # One factor 8 per layer from gauge redundancy, one 1/2 for every temporal link.
    return [Q(v * 8**4, 2**16) for v in out]


def temporal():
    # Link Fourier basis on the spatial torus. Gauss selects the complete cycle space.
    def x(i, j):
        return 1 << (2 * (i % 4) + j % 2)

    def y(i, j):
        return x(i, j) << 8

    vertices = [x(i, j) | x(i - 1, j) | y(i, j) | y(i, j - 1) for i in range(4) for j in range(2)]
    states = [m for m in range(2**16) if all((m & v).bit_count() % 2 == 0 for v in vertices)]
    require(len(states) == 512)
    coeff = Counter({0: 1})
    for i in range(4):
        for j in range(2):
            p = x(i, j) | x(i, j + 1) | y(i, j) | y(i + 1, j)
            updated = Counter()
            for m, v in coeff.items():
                updated[m] += 3 * v
                updated[m ^ p] += v
            coeff = updated
    # T= A V A with V=product (3I+flip_p)/2. Store 2^8 T.
    D = {m: 2 ** (32 - m.bit_count()) for m in states}

    def shift(a, b):
        return -1 if a & b else 1

    def insert(a, i, adjoint):
        q = y(i, 0) | y(i, 1)
        return [(a, shift(a, y(i, 0))), (a ^ q, shift(a if adjoint else a ^ q, y(i, 0)))]

    sums = [0] * 4
    for a in states:
        for flip, v in coeff.items():
            b = a ^ flip
            # Contribution through a fixed intermediate b, including both time factors.
            u = D[b] ** 2 * D[a] * v

            def right(z):
                return u * D[z] * coeff[b ^ z]

            sums[0] += right(a)
            for c, w in insert(a, 1, False):
                sums[1] += w * right(c)
                for j in (2, 3):
                    for d, r in insert(c, 3, j == 3):
                        sums[j] += w * r * right(d)
    return [Q(v, 2 ** (16 + i)) for v, i in zip(sums, (0, 1, 2, 2), strict=True)]


if __name__ == "__main__":
    first = spatial()
    second = temporal()
    require(first == second)
    z, q, n, b = first
    require(0 < q < z and 0 < n <= z and n != b)
    print("two axes agree: dimension 512, 32 slice orbits, physical normalization")
    print("Z", z)
    print("one insertion / Z", q / z)
    print("HS norm squared / Z", n / z)
    print("adjoint instead / Z", b / z)
    print("difference / Z", (n - b) / z)
