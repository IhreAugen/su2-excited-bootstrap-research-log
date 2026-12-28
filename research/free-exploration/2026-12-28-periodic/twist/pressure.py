"""Magnetic signs only change the short-box wave data. Use the tangent dual form unchanged."""

from pathlib import Path
from functools import cache
from collections import defaultdict
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tangent"))
from energy import (  # noqa: E402
    diagonal,
    MAX,
    FIRST,
    LAST,
    Q,
    need,
    ALPHA,
    BETA,
    BASE,
    CAP,
    V,
    U,
    LONG,
    r,
    Poly,
    mon,
    trial,
    inputs,
    bilinear,
    pen,
    cost_bound,
)  # noqa: E402
from polarized import prove  # noqa: E402
from spectrum import SHAPE, LOWER  # noqa: E402
from shift import exp_power  # noqa: E402
from assemble import matrices  # noqa: E402
from graded import rank  # noqa: E402


@cache
def signed(sign):
    need(sign in (0, 1, 2), "sign")
    old, old_levels, cube = inputs()
    A = defaultdict(Q)
    for row in (HERE.parent / "tiers" / "moments.txt").read_text().splitlines():
        i, j, e, v = row.split()
        A[int(i), int(j), int(e)] = Q(v)
    p = [Q()] * 16
    p[15] = old[0][15]
    for line in (HERE / "changes.txt").read_text().splitlines():
        t, i, j, e, v = line.split()
        a, b, q = map(int, (i, j, e))
        scale = sign if t == "1" else (sign % 2) * 2
        if not a:
            need((a, b, q) == (0, 15, 0), "pressure label")
            p[15] -= scale * Q(v)
        else:
            A[a, b, q] -= scale * Q(v)
    logs = {}
    for (i, j, e), v in A.items():
        need(0 < i <= j <= 7 and e >= 12, "layer")
        if v:
            logs[i, j, e] = logs[j, i, e] = v
        if j - i <= 1:
            p[i + j] += Q(e, 4) * v
    layers = exp_power(logs, 7)
    N = {(i, j): Q() for i in range(8) for j in range(8)}
    kinetic = defaultdict(Q)
    for (i, j, q), v in layers.items():
        N[i, j] += v
        kinetic[i, j] += Q(q, 4) * v
    H, W = matrices(p, N, 7)
    need(all(kinetic[k] == v for k, v in H.items()) and rank(N, range(8)) == 8, "derivative")
    if not sign:
        need(old == (p, N, H, W) and old_levels == layers, "periodic comparison")
    return (p, N, H, W), layers, cube


@cache
def lower(sign):
    (_, N, H, W), _, _ = signed(sign)
    A = trial(7, SHAPE)
    return (r * bilinear(W, A, A) - bilinear(H, A, A) - LOWER * r * r * bilinear(N, A, A)).drop(2)


@cache
def blocks(end, sign):
    # Three vectors z0, z1, u enter the residual as z0 + h z1 + beta D u.
    need(MAX <= end <= LAST, "extrapolation")
    for q in range(12, 65):
        diagonal(q, end)
    need(all(b > a for a, b in zip(diagonal(63, end), diagonal(64, end), strict=True)), "slopes")
    _, layers, _ = signed(sign)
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


def polynomials(R, loss, sign, extra=8):
    need(FIRST <= R <= LAST, "range")
    (p, N, H, W), _, (_, G, K, C) = signed(sign)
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
    for (i, j), M in blocks(max(MAX, R), sign).items():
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


@cache
def propose(R, sign):
    w = pen(R, lambda t, v: polynomials(t, v, sign))
    return w, cost_bound(R, polynomials(R, w, sign))


@cache
def checked(R, w, eps, sign):
    details = prove(polynomials(R, w, sign), R, eps)
    m = min(lower(sign).bernstein(R))
    need(m > 0, "signed lower")
    return (*details, m)
