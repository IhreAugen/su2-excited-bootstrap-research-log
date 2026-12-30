"""Check normalization on a rational SU(2) field. Test the earlier cost
against the new frozen multipliers, without repeating the SDP search.
"""

from fractions import Fraction as F
from itertools import combinations
import json
from loops import V, need, hop
import duals


def conj(t):
    a, b, c, d = t
    return a, -b, -c, -d


def mul(P, Q):
    a, b, c, d = P
    x, y, z, w = Q
    return (
        a * x - b * y - c * z - d * w,
        a * y + b * x + c * w - d * z,
        a * z - b * w + c * x + d * y,
        a * w + b * z - c * y + d * x,
    )


def field(k):
    x, y, z = k % 7 - 2, k % 4 + 1, k % 5 - 3
    h = 1 + x * x + y * y + z * z
    return tuple(F(i, h) for i in (2 - h, 2 * x, 2 * y, 2 * z))


def dot(P, Q):
    return sum(t * w for t, w in zip(P, Q, strict=True))


def check():
    es = [(v, d) for v in V for d in range(3)]
    U = {e: field(k) for k, e in enumerate(es)}
    flow = {e: [] for e in es}
    basis = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    for k, v in enumerate(V):
        for i, j in combinations(range(3), 2):
            path = [(v, i), (hop(v, i), j), (hop(v, j), i), (v, j)]

            def face(E):
                a, b, c, d = E
                w = mul(mul(a, b), conj(mul(d, c)))[0]
                return w * (-1) ** ((k + 1) * (1 + i) + j)

            args = [U[t] for t in path]
            ref = face(args)
            for d, e in enumerate(path):

                def act(P):
                    return face(args[:d] + [P] + args[d + 1 :])

                A = [act(z) for z in basis]
                g = [act(mul(z, U[e])) for z in basis[1:]]
                need(dot(A, A) == 1 and dot(A, U[e]) == ref, "staple")
                flow[e].append((ref, A, g))
    raw = F()
    cross = F()
    square = F()
    W = F()
    for edge, vals in flow.items():
        need(len(vals) == 4, "links")
        h = sum(w for w, _, _ in vals)
        square += h * h
        W += h / 4
        vec = [sum(t[j] for _, _, t in vals) for j in range(3)]
        raw += dot(vec, vec) / 4
        for (_, P, _), (_, Q, _) in combinations(vals, 2):
            cross += dot(P, Q)
    need(
        raw == 54 + cross / 2 - square / 4 and square / 4 > F(2, 27) * W * W,
        "normalization",
    )
    print(
        "rational signed field",
        "Gamma floor x1e9",
        raw * 10**9 // 1,
        "exact identity PASS",
    )
    data = json.loads((duals.HERE / "dual.json").read_text())

    def n(q):
        return (F(q, 4) + 54 * F(".120682")) / F("1.19")

    previous = duals.cap
    try:
        duals.cap = lambda k: F(216)
        for q in (45, 46):
            try:
                duals.primary(q, data[str(q)], n, duals.PROFIT, 92)
            except ArithmeticError as err:
                need(err.args[0][0] == "scalar residuals", "unexpected failure")
                print(
                    "start",
                    q,
                    "old cost fails at fixed weights, min floor x1e9",
                    min(err.args[0][1]) * 10**9 // 1,
                )
            else:
                raise ValueError("missing negative control")
    finally:
        duals.cap = previous


if __name__ == "__main__":
    check()
