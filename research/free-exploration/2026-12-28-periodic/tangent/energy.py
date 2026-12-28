"""Extrapolate the certified neutral support and test the quadratic form over [0,R]."""

from fourth import FIRST, LAST, Q, need, P, LAMBDA
from polarized import (
    BASE,
    CAP,
    ALPHA,
    BETA,
    V,
    U,
    LONG,
    MAX,
    support,
    inputs,
    mon,
    r,
    Poly,
    bilinear,
    trial,
    pen,
    cost_bound,
)  # noqa: F401
from functools import cache


@cache
def diagonal(q, end):
    h = Q(q, 4)
    lo = BASE * end**2
    s = h + lo - end / MAX * (h + BASE * MAX**2 - support(q))
    d = h + CAP * end**2 + end * (h + P) / LAMBDA - s
    rem = s - BETA * d
    need(12 <= q and d > 0 and rem > 0 and s <= h - lo, "support", q, end)
    return s, d, rem


@cache
def blocks(end):
    # Three vectors z0, z1, u enter the residual as z0 + h z1 + beta D u.
    need(MAX <= end <= LAST, "extrapolation")
    for q in range(12, 65):
        diagonal(q, end)
    need(all(b > a for a, b in zip(diagonal(63, end), diagonal(64, end), strict=True)), "slopes")
    _, layers, _ = inputs()
    keys = [(i, j) for i in range(3) for j in range(i, 3)]
    blocks = {key: {(i, j): Q() for i in range(8) for j in range(8)} for key in [*keys, (-1, -1)]}
    for (i, j, q), v in layers.items():
        if not q:
            continue
        s, d, left = diagonal(q, end)
        factors = 1, Q(q, 4), BETA * d
        for k, M in blocks.items():
            a, b = k
            term = ALPHA * s + BETA * d if a < 0 else factors[a] * factors[b] / left
            M[i, j] += term * v
    return blocks


def polynomials(R, loss, extra=8):
    need(FIRST <= R <= LAST, "range")
    (p, N, H, W), _, (_, G, K, C) = inputs()
    zeta = 1 - r * r / (R * R)
    b = Poly(p[:15]) + loss * mon(14) * (1 + 15 * zeta + extra * zeta * zeta * zeta * zeta)
    v = trial(6, V) + [Poly(0)]
    u = [Q(a) * mon(8 - i % 2) for i, a in enumerate(U)]
    z = [Poly(0)] + [
        b * v[i] - r * sum(p[j + 1 - i] * v[j] for j in range(i + 1, 7)) for i in range(1, 8)
    ]
    y = [Poly(0)] + [v[i] - r * v[i - 1] for i in range(1, 8)]

    def square(M, x):
        return bilinear(M, x, x)

    def form(x):
        return square(H, x) + b * square(N, x) - r * square(W, x)

    vec = z, y, u
    left = form(v) + ALPHA * form(u)
    for (i, j), M in blocks(max(MAX, R)).items():
        left -= bilinear(M, u, u) if i == -1 else (1 + (i != j)) * bilinear(M, vec[i], vec[j])
    a = trial(7, LONG)
    n = square(G, a)
    val = r * square(C, a) - square(K, a)
    return [
        (b - BASE * r * r).drop(2),
        (CAP * r * r - b).drop(2),
        left.drop(14),
        n,
        val.drop(2),
        val - Q(3, 2) * b * n,
    ]


def propose(R):
    lo = pen(R, polynomials)
    return lo, cost_bound(R, polynomials(R, lo))
