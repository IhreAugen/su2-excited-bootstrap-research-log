"""Direct rows, with the six-layer band at either parity, rounded high
weights and angular lower bounds obtained from Gram forms."""

from table import deleted, job, COUPLING, HEIGHT, WIDTH
from angular_fit import records
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path
import gzip
import sys
from lift_direct import load, anchor_ids, interferences, cycles, verify
from cross_blocks import sectors, certify
from flint import fmpq, fmpq_mat


def shared_neutral(outputs, X, rho, L, *, projected=False, legacy_control=False):
    core, terms = outputs
    bracket = WIDTH == 44 and projected and not legacy_control
    for r in (rho, 71000, 70975) if bracket else (rho, 71000):
        t = fmpq(r, 10**5)
        y = fmpq_mat([[X[i][1]] for i in core])
        T = (
            fmpq_mat(len(core), len(core))
            if projected
            else y * y.transpose() * (t * fmpq(L.denominator, 4 * L.numerator))
        )
        for i, j, k, w in terms:
            c, d = X[k]

            def u(a):
                x, z = X[core[a]]
                return fmpq(w, 10**9) * (x * c - z * d)

            a, b = u(i), u(j)
            if not a + b:
                continue
            v = a * b / (a + b)
            T[i, j] -= v
            T[j, i] -= v
            T[i, i] += v - (1 - t * t) * a
            T[j, j] += v - (1 - t * t) * b
        if projected:
            if r == rho:
                row = fmpq_mat([[1] * len(core)])
                lost = -(row * T * row.transpose())[0, 0]
                extra = (
                    (row * y)[0, 0] ** 2 * t / (4 * fmpq(L.numerator, L.denominator))
                )
                verify(0 < extra < lost, "unrestricted mode")
                print(
                    "unrestricted rank correction, floor x1e9",
                    int((extra * 10**9 / lost).floor()),
                )
            # Columns e_i - (x_i/x_last) e_last span the exact constraint.
            n = len(core)
            B = fmpq_mat(n, n - 1)
            for i in range(n - 1):
                B[i, i] = 1
                B[n - 1, i] = -fmpq(X[core[i]][0], X[core[-1]][0])
            T = B.transpose() * T * B
            print("restricted dimension", T.nrows())
        bad = sum(x <= 0 for x in (-T).charpoly().coeffs())
        verify((r == rho or (bracket and r == 71000)) == (bad == 0), "neutral")
        print("rho", r, "nonpositive coefficients", bad, flush=True)


def raw(data, i, pairs, outputs, groups, claims, *, projected=False, improvements=()):
    M, Q, S, scale, K = data
    (s, cut, k, m, rho), eps, b = job(i)
    n = len(K)
    L = 1 / COUPLING
    cost = 54 * HEIGHT
    first = WIDTH + (1 if (WIDTH + int(s in (2, 3))) % 2 else 2)
    use = [u for u in range(n) if S[u] == s and Q[u] > cut and u not in deleted(i)]
    X = dict(zip(use, pairs, strict=True))
    if (s, cut) == (0, 0) and rho < 100000:
        shared_neutral(
            outputs,
            X,
            rho,
            cost * L,
            projected=projected,
            legacy_control=bool(improvements),
        )
    if k >= 0:
        verify(8 * rho * rho >= (8 - k) * 10**10, "cycles")
    if i == 0 or deleted(i):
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
    if improvements:
        verify(len(improvements) == 6 and 2 * t <= 1 - u * u, "six-layer assumption")
    P = []
    N = []
    D = []
    E = []
    for q in range(max(Q) + 1):
        p = F(q, 4) + F(447000 - m, 10**5)
        a = L * (F(q, 4) + cost)
        if first <= q < first + 12 and q % 2 == first % 2:
            cap = F([21, 21, 21, 28, 36, 36][(q - first) // 2] * q, 126)
            # Normalised tangent at 1/2, restored in the physical units.
            d = p - u * u * a - (1 - u * u) * cap - t * (F(5, 4) * a - cap)
            if improvements:
                d += t * a * improvements[(q - first) // 2]
            E.append(eps)
        else:
            d = p - a - v * a
            E.append(0)
        P.append(floor(p * scale))
        N.append(ceil(a * scale))
        D.append(floor(d * scale))
    verify(min(D[first::2]) > 0, "omitted diagonal")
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
    gain = {}
    npiv = 0
    if s < 2 or WIDTH == 44:
        for j, H, terms in groups:
            if j not in X:
                continue
            a, z = X[j]
            c = next(claims)
            verify(c >= 0, "goal")
            if not c:
                continue

            def value(h):
                if h >= n:
                    return (a - z) * flow.get(h, 0)
                if h not in X:
                    return 0
                link = {j, h}
                if not cut and (
                    link == {0, 4}
                    or (len(link & {3, 7}) == 1 and not link & {104, 349})
                ):
                    return 0
                b, t = X[h]
                return a * b - z * t

            v = c * 1000 * a * a
            certify(H, v, value, terms)
            npiv += H.nrows()
            gain[j] = gain.get(j, 0) + v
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
        t += 100000 * gain.get(j, 0)
        verify(t > 0, "low", j, t)
        bound.append(t * 10**12 // (scale * 100000 * a * a))
    print(s, cut, k, m, len(use), len(flow), npiv, min(bound), flush=True)


def run(graph, tape, pairs, targets):
    idx = anchor_ids()
    outputs = interferences(idx)
    cycles(idx)
    data = load(graph, 41)
    from cross_local import compare

    compare(tape)
    groups = list(sectors(tape, 32, lambda i: True))
    with gzip.open(targets, "rt") as f:
        claims = iter(map(int, f.read().split()))
    print("s cut nu floor rows high_neighbours pivots min_slack_x1e12")
    for i, p in records(pairs):
        raw(data, i, p, outputs, groups, claims)
    verify(next(claims, None) is None, "claims")
    print("PASS high neighbours and exact Gram forms")


if __name__ == "__main__":
    from tape import verify as digest

    graph, tape, path, targets = map(Path, sys.argv[1:])
    digest("A", tape)
    run(graph, tape, path, targets)
