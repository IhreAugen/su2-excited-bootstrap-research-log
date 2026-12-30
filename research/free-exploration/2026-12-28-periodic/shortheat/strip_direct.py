"""Original graph, two residual factors, high-row weights rounded up.
No compressed Schur sums from strip_rows are used.
"""

import argparse
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path
from lift_direct import load, anchor_ids, interferences, neutral, cycles, verify
from strip_rows import plan, records


def raw(data, i, pairs, outputs):
    M, Q, S, scale, K = data
    (s, cut, k, m, rho), eps, b = plan(i)
    n = len(K)
    L = F(1000, 1065 if (s, cut) == (1, 0) else 1072)
    cost = 54 * F(95514 if (s, cut) == (1, 0) else 97114, 10**6)
    use = [u for u in range(n) if S[u] == s and Q[u] > cut]
    X = dict(zip(use, pairs, strict=True))
    if (s, cut) == (0, 0):
        neutral(outputs, X, rho, cost * L, 41)
    if k >= 0:
        verify(8 * rho * rho >= (8 - k) * 10**10, "cycles")
    if i == 0:
        verify(
            all(
                t % 2 == (bin(g // 2).count("1") % 2) for t, g in zip(Q, S, strict=True)
            ),
            "parity",
        )
    u = F(10000 - eps, 10000)
    v = F(b, 10000)
    t = (1 - u) ** 2 / v
    verify(0 < u < 1 and L * (1 + v) < 1 and t <= 1 - u * u, "strip")
    P = []
    N = []
    D = []
    E = []
    for q in range(max(Q) + 1):
        p = F(q, 4) + F(447000 - m, 10**5)
        a = L * (F(q, 4) + cost)
        if 42 <= q < 54 and not q % 2:
            cap = F([21, 21, 21, 28, 36, 36][(q - 42) // 2] * q, 126)
            # Normalised tangent at 1/2, restored in the physical units.
            d = p - u * u * a - (1 - u * u) * cap - t * (F(5, 4) * a - cap)
            E.append(eps)
        else:
            d = p - a - v * a
            E.append(0)
        P.append(floor(p * scale))
        N.append(ceil(a * scale))
        D.append(floor(d * scale))
    verify(min(D[42::2]) > 0, "omitted diagonal")
    flow = {}
    for j, (a, z) in X.items():
        for h, w in K[j]:
            if h >= n:
                inflow = M[j] * w * (10000 * (a - z) + E[Q[h]] * z)
                if inflow:
                    flow[h] = flow.get(h, 0) + inflow
    for h, inflow in flow.items():
        den = M[h] * 10000 * D[Q[h]]
        flow[h] = inflow // den + 1
        verify(den * flow[h] > inflow, "high")
    bound = []
    for j, (a, z) in X.items():
        t = (P[Q[j]] * a * a - N[Q[j]] * z * z) * 100000
        for h, w in K[j]:
            if h >= n:
                t -= 10 * w * (10000 * (a - z) + E[Q[h]] * z) * flow.get(h, 0)
            elif h in X:
                b, v = X[h]
                L0 = {j, h}
                change = L0 == {0, 4} or (len(L0 & {3, 7}) == 1 and not L0 & {104, 349})
                t -= w * (rho if change else 100000) * (a * b - z * v)
        verify(t > 0, "low", j, t)
        bound.append(t * 10**12 // (scale * 100000 * a * a))
    print(s, cut, k, m, len(use), len(flow), min(bound), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("graph", type=Path)
    p.add_argument("pairs", type=Path)
    args = p.parse_args()
    idx = anchor_ids()
    outputs = interferences(idx)
    cycles(idx)
    data = load(args.graph, 41)
    print("s cut nu floor rows high_neighbours min_slack_x1e12")
    for i, pairs in records(args.pairs):
        raw(data, i, pairs, outputs)
    print(
        "PASS direct high weights, signed cycles and neutral characteristic polynomial"
    )


if __name__ == "__main__":
    main()
