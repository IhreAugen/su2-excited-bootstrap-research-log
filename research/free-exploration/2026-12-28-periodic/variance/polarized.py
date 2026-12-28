"""Two quadratic forms on the short torus and the ordinary cubic trial."""

from supporting import MAX, ALPHA, BETA, BASE, CAP, support, upper, leftover, Q, need
from spectrum import bilinear, trial, r
from combined import Poly, mon, inputs, prove, pen, cost_bound
from functools import cache
import sys

V = ("0", ".02633", ".04453", ".04462", ".09409", ".18066", ".48231")
U = ("0", ".05462", "-.01631", ".08713", "-.08431", ".53435", "-.15269", "4.17611")
LONG = ("0", ".002125", ".003225", ".006371", ".003", ".033915", ".096834", ".373689")


@cache
def tables():
    _, C, _ = inputs()
    n = 8
    P = [{(i, j): Q() for i in range(n) for j in range(n)} for _ in range(7)]
    for (i, j, q), c in C.items():
        if q == 0:
            continue
        need(12 <= q and min(i, j) > 0 and max(i, j) < n, "electric")
        t = Q(q, 4)
        penalty = BETA * upper(q)
        inv = 1 / leftover(q)
        for tab, factor in zip(
            P,
            (
                inv,
                t * inv,
                t * t * inv,
                penalty * inv,
                penalty * t * inv,
                penalty * penalty * inv,
                ALPHA * support(q) + penalty,
            ),
            strict=True,
        ):
            tab[i, j] += factor * c
    return P


def polynomial(R, loss, amplitude=16):
    need(0 < R <= MAX, "interval")
    (p, N, H, W), _, (_, G, K, D) = inputs()
    b = Poly(p[:15]) + loss * mon(14) * (amplitude - (amplitude - 1) * r * r / (R * R))
    v = trial(6, V) + [Poly(0)]
    u = [Q(a) * mon(7 + int(i % 2 == 0)) for i, a in enumerate(U)]
    y = [Poly(0)] + [v[i] - r * v[i - 1] for i in range(1, 8)]
    z = [Poly(0)] + [
        b * v[i] - r * sum(p[j] * v[i + j - 1] for j in range(2, 9 - i)) for i in range(1, 8)
    ]

    def form(x):
        return bilinear(H, x, x) + b * bilinear(N, x, x) - r * bilinear(W, x, x)

    A, B, C, E, F, J, L = tables()
    rem = bilinear(A, z, z) + 2 * bilinear(B, y, z) + bilinear(C, y, y)
    rem += 2 * bilinear(E, z, u) + 2 * bilinear(F, y, u) + bilinear(J, u, u)
    lower = form(v) + ALPHA * form(u) - bilinear(L, u, u) - rem
    a = trial(7, LONG)
    n = bilinear(G, a, a)
    rew = r * bilinear(D, a, a) - bilinear(K, a, a)
    return [
        (b - BASE * r * r).drop(2),
        (CAP * r * r - b).drop(2),
        lower.drop(14),
        n,
        rew.drop(2),
        rew - Q(3, 2) * b * n,
    ]


def propose(R):
    loss = pen(R, polynomial)
    test = polynomial(R, loss)
    e = cost_bound(R, test)
    return loss, e


if __name__ == "__main__":
    for x in sys.argv[1:]:
        R = Q(x)
        w, e = propose(R)
        print(R, w, e, *(a * 10**12 // 1 for a in prove(polynomial(R, w), R, e)), flush=True)
