"""Recover ordinary exponentials with FLINT. Directly evaluate a trial
with 126 or 112 additional coordinates. Solve the full projected
residual Gram system with Arb instead of rounded Schur minors.
"""

from pathlib import Path
from flint import arb as R, arb_mat, ctx
import json, sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "eighth"))
from rebuild_wave import recover, require

ctx.prec = 384


def run(label, bound, cap):
    (p, N, H, W), layers, final = recover(label[0], int(label[1]), 8, ends=True)
    u, v, y = [
        [R(k) / 10**10 for k in arr]
        for arr in json.loads((HERE / "trial.json").read_text())[label]
    ]
    price = R(bound) / 10**9
    shift = R(54 if label[0] == "A" else 81) * 120682 / 10**6
    lam = R(119) / 100
    ids = range(9)

    def form(M, x):
        return sum(x[i] * x[j] * M[i, j] for i in ids for j in ids)

    score = form(W, v) - form(H, v) - price * form(N, v)
    score -= form(W, y) + (form(H, y) + shift * form(N, y)) / lam
    norm = form(N, u)
    rho = (form(W, u) - form(H, u)) / norm
    labels = sorted(q for q, g in layers.items() if g.get((8, 8), 0))
    require(not any(final[q] for q in range(len(final)) if q not in labels))
    if cap:
        m = 8 + len(labels)
        G = arb_mat(m, m)
        r = arb_mat(m, 1)
        for i in range(8):
            r[i, 0] = sum(u[j] * (W[i, j] - H[i, j] - rho * N[i, j]) for j in ids)
            for j in range(8):
                G[i, j] = N[i, j]
    for k, q in enumerate(labels, 8):
        e = R(q) / 4
        edge = (e + shift) / lam
        n = [R(layers[q].get((8, i), 0)) for i in ids]
        w = [
            e * n[i + 1] + sum(p[j] * n[i + 1 - j] for j in range(2, i + 2))
            for i in range(8)
        ] + [R(final[q])]
        require(n[-1] > 0)
        T = sum((w[i] - (e + price) * n[i]) * v[i] for i in ids)
        V = sum((w[i] + edge * n[i]) * y[i] for i in ids)
        t = (T + V) / (n[8] * (e + price + edge))
        score += (
            2 * t * T - t * t * n[8] * (e + price) + 2 * t * V - t * t * n[8] * edge
        )
        if cap:
            for j in range(8):
                G[j, k] = G[k, j] = n[j]
            G[k, k] = n[8]
            r[k, 0] = sum(u[i] * (w[i] - (e + rho) * n[i]) for i in ids)
    require(score > 0)
    print(label, "positive", score.str(16), "rows", len(labels))
    if cap:
        solution = G.solve(r)
        sigma = (r.transpose() * solution)[0, 0] / norm
        require(rho > R("3.9611") and sigma > 0)
        top = rho + sigma / (rho - R("3.9611"))
        require(top < R(cap) / 10**6)
        print(label, "size", m, "variance", sigma.str(16), "Temple", top.str(16))


if __name__ == "__main__":
    for row in [
        ("A0", 4472520401, 4472633),
        ("A1", 4471404914, 4471504),
        ("A2", 4470303763, 4470395),
        ("B0", 6698060876, None),
    ]:
        run(*row)
