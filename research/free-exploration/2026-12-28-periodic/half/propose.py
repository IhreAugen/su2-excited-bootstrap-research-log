"""Select witnesses. The separate tests always reassemble the five polynomial inequalities."""

from uniform import compare, prove, tail, Q
from integer import routes


def up(x, b):
    return Q(-(-x * b // 1), b)


def suggest(R):
    pen = Q(1)
    # Estimate the next endpoint value by a secant step; no certificate relies on convergence.
    z = compare(R, Q(1, 2))[1](R)
    for _ in range(4):
        f = compare(R, pen)[1](R)
        if not f:
            break
        nxt = pen - f * (pen - Q(1, 2)) / (f - z)
        pen = up(nxt, 10**9)
    pen = up(pen * Q("1.0001"), 10**5)
    h = compare(R, pen)
    eps = up(
        max(-v / (w - v) for v, w in zip(h[-1].bernstein(R), (h[2] + h[-1]).bernstein(R), strict=True)),
        10**8,
    ) + Q(1, 10**8)
    prove(h, R, eps)
    attempts = []
    for n in range(100, 201):
        t = Q(n, 10)
        d = eps * t + Q(3, 2) * sum(tail(R, t))
        g, B = max(
            [(Q(p["gap"]) / t, Q(p["budget"])) for p in routes() if Q(p["budget"]) > d] + [(Q(), Q())]
        )
        attempts.append((-g, d, t, B))
    a, d, t, B = min(attempts)
    print(float(R), float(pen), float(eps), float(t), float(B), -a, round(float(d), 10), flush=True)


if __name__ == "__main__":
    for R in (
        "0.45",
        "0.47",
        "0.4735",
        "0.475",
        "0.48",
        "0.49",
        "0.495",
        "0.5",
        "0.501",
        "0.502",
        "0.503",
        "0.504",
        "0.505",
        "0.506",
        "0.507",
    ):
        suggest(Q(R))
