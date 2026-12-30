"""Upper bounds on the true short-box vacuum shifts, with no series extrapolation.
A positive compression off the one vector W1 pays the residual at each electric level.
Only columns 1,...,7 enter the trial, so column 8 suffices to square its residual."""

from fractions import Fraction as Q
from pathlib import Path
from math import floor
import sys
from table import job, HEIGHT, COUPLING, need

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "eighth"))
from moments8 import inputs

PRICE = (Q("4.4961"), Q("4.4946"), Q("4.4932"))
BLEND = Q(46, 100)
V = (0, 10000, 9800, 9617, 9368, 8803, 7575, 5021)


def primary(j, b):
    (p, N, H, W), M, _ = inputs(8, j)
    need(job(20)[0][3] == 46700, "neutral projected floor")

    def support(q):
        if not q:
            return b
        a = b - Q("4.003")
        return BLEND * a + (1 - BLEND) * (
            b + Q(q, 4) - (Q(q, 4) + 54 * HEIGHT) / COUPLING
        )

    need(COUPLING > 1 and support(12) > 0, "all neutral layers")
    form = sum(
        x * y * (H[i, k] + b * N[i, k] - W[i, k])
        for i, x in enumerate(V)
        for k, y in enumerate(V)
    )
    overlap = sum(N[1, k] * y for k, y in enumerate(V))
    need(overlap and N[1, 1] == Q(3, 2), "column")
    paid = Q(0)
    projected = Q(0)
    check = Q(0)
    rawnorm = Q(0)
    for q in sorted({q for _, _, q in M}):
        need(q == 0 or q >= 12, "neutral")
        z = [Q() for _ in range(9)]
        for k, y in enumerate(V):
            z[k] += (Q(q, 4) + b) * y
            z[k + 1] -= Q(q, 4) * y
            for d in range(2, k + 2):
                z[k + 1 - d] -= p[d] * y

        def pair(i):
            return sum(M.get((i, r, q), Q()) * t for r, t in enumerate(z))

        u = [pair(i) for i in range(9)]
        check += sum(x * y for x, y in zip(V, u[:8], strict=True))
        n = sum(x * y for x, y in zip(z, u, strict=True))
        rawnorm += n
        need(q == 12 or u[1] == 0, "one plaquette")
        if q == 12:
            n -= u[1] ** 2 / N[1, 1]
        need(n >= 0, "norm")
        projected += n
        paid += n / support(q)
    need(check == form and form > paid, "Schur margin", j, float((form - paid) / 10**8))
    return form, paid, rawnorm, projected, support(12)


def alternate(j, b):
    from flint import fmpq as F, fmpq_mat as Mat
    from rebuild_wave import recover

    (p, N, H, W), layers = recover("A", j)
    price = F(b.numerator, b.denominator)

    def mat(A, n):
        return Mat([[A.get((i, k), 0) for k in range(n)] for i in range(n)])

    v = Mat([[x] for x in V])
    G = price * mat(N, 8) + mat(H, 8) - mat(W, 8)
    # U*psi_k encodes -W psi_k, split into its h-dependent and scalar parts.
    U = Mat(9, 8)
    T = Mat(9, 8)
    for a in range(8):
        for i in range(a):
            U[i, a] = -p[a + 1 - i]
        U[a, a] = price
        T[a, a] = F(1, 4)
        T[a + 1, a] = -F(1, 4)
    check = Mat(8, 8)
    bill = Mat(8, 8)
    norm = Mat(8, 8)
    reduced = Mat(8, 8)
    for q, A in layers.items():
        P = mat(A, 9)
        D = U + q * T
        P0 = Mat([[P[r, k] for k in range(9)] for r in range(8)])
        check += P0 * D
        norm += D.transpose() * P * D
        if q == 12:
            x = Mat([[P[r, 1]] for r in range(9)])
            need(P[1, 1] == F(3, 2))
            P -= x * x.transpose() / P[1, 1]
        R = D.transpose() * P * D
        reduced += R
        support = (
            (
                price
                - F(46, 100) * F(4003, 1000)
                + F(54, 100) * (F(q, 4) - F(25, 29) * (F(q, 4) + F(616113, 100000)))
            )
            if q
            else price
        )
        need(support > 0)
        bill += R / support
    need(check == G and G == G.transpose(), "layer contraction")
    # Contrast with the ordinary Temple test on the whole degree-seven
    # trial space. Its pencil is positive for these choices of B.
    pencil = norm - (price - F(4003, 1000)) * G
    need(pencil == pencil.transpose(), "symmetric pencil")
    for k in range(1, 9):
        corner = Mat([[pencil[a, r] for r in range(k)] for a in range(k)])
        need(corner.det() > 0, "Temple exclusion", j, k)
    need(min((-pencil).charpoly().coeffs()) > 0, "Temple polynomial")
    print(
        "j", j, "Temple pencil: eight positive leading minors and positive coefficients"
    )

    def value(A):
        t = (v.transpose() * A * v)[0, 0]
        return Q(int(t.numerator), int(t.denominator))

    return tuple(value(A) for A in (G, bill, norm, reduced))


if __name__ == "__main__":
    print("j B min_q12_x1e9 shifted_form residual_cost margin (floor x1e12)")
    for j, b in enumerate(PRICE):
        a, r, z, t, f = primary(j, b)
        if "--alternate" in sys.argv:
            need((a, r, z, t) == alternate(j, b), "independent resolvent form", j)
        print(j, b, floor(f * 10**9), *(floor(x * 10000) for x in (a, r, a - r)))
    if "--alternate" in sys.argv:
        print("PASS independent polynomial reconstruction, all eight columns")
