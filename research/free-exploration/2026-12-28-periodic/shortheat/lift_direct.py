"""A separate uncondensed test on all orbits. Independent high weights,
diagonal rounding and signed characteristic polynomials. Requires python-flint.
"""

import argparse
from math import ceil, floor
from pathlib import Path
from fractions import Fraction
from flint import fmpq as F, fmpq_mat
from window_a import authenticate
from lift_rows import weights
from cross_pairs import anchor_ids, interferences, cycles, verify


def load(file, width):
    authenticate(file, width)
    m = []
    q = bytearray()
    flux = bytearray()
    with file.open() as f:
        n, N, e, unit = map(int, next(f).split())
        for i in range(N):
            j, h, s, t, _ = next(f).split(maxsplit=4)
            verify(
                i == int(j)
                and 288 % int(h) == 0
                and ((0 < int(t) <= width) == (i < n)),
                "id",
            )
            m.append(int(h))
            q.append(int(t))
            flux.append(int(s))
        rows = [[] for _ in range(n)]
        for _ in range(e):
            i, j, w = map(int, next(f).split())
            verify(
                i < n and w > 0 and flux[i] == flux[j] and m[i] * w % m[j] == 0, "bond"
            )
            rows[i].append((j, w))
        verify(not f.read(), "end")
    print("orbits", n, N, "transitions", e, flush=True)
    return m, q, flux, unit, rows


def neutral(outputs, x, rho, L, width):
    core, terms = outputs
    A = fmpq_mat(54, 54)
    D = [F(0) for i in core]
    for p, t, k, w in terms:
        v, z = x[k]

        def link(i):
            a, b = x[core[i]]
            return F(w, 10**9) * (a * v - b * z)

        d, e = link(p), link(t)
        if d + e == 0:
            continue
        h = d * e / (d + e)
        A[p, t] -= h
        A[t, p] -= h
        A[p, p] += h
        A[t, t] += h
        D[p] += d
        D[t] += e
    y = fmpq_mat([[x[i][1]] for i in core])
    R = y * y.transpose() * F(L.denominator, 4 * L.numerator)
    for factor in [rho, 72000 if width == 41 else 71000]:
        r = F(factor, 100000)
        T = A + r * R
        for i, b in enumerate(D):
            T[i, i] -= (1 - r * r) * b
        bad = sum(v <= 0 for v in (-T).charpoly().coeffs())
        verify((bad == 0) == (factor == rho), "polynomial")
        print("rho", factor, "nonpositive coefficients in det(xI+M)", bad, flush=True)


def direct(data, width, trial, pairs, outputs):
    m, q, flux, unit, rows = data
    s, cut, mode, gap, rho = trial
    n = len(rows)
    low = [i for i in range(n) if flux[i] == s and q[i] > cut]
    x = dict(zip(low, pairs, strict=True))
    # Rational constants read here independently of the pressure JSON.
    lam, b = (1065, 95514) if s == 1 and cut == 0 else (1072, 97114)
    cost = 54 * Fraction(b, 10**6)
    rate = Fraction(1000, lam)
    if s == 0 and cut == 0:
        neutral(outputs, x, rho, cost * rate, width)
    if mode >= 0:
        verify(8 * rho**2 >= (8 - mode) * 10**10, "line inequality")
    diag = []
    for e in range(max(q) + 1):
        h = Fraction(e, 4)
        p = unit * (h + Fraction(447000 - gap, 10**5))
        w = unit * rate * (h + cost)
        diag.append((floor(p), ceil(w), floor(p - w)))
    verify(diag[width + 2][-1] > diag[width + 1][-1] > 0, "omitted")
    flow = {}
    for i, (a, b) in x.items():
        if a == b:
            continue
        for j, w in rows[i]:
            if j >= n:
                flow[j] = flow.get(j, 0) + m[i] * w * (a - b)
    for j, v in flow.items():
        d = m[j] * diag[q[j]][2]
        flow[j] = 1 + v // d
        verify(flow[j] * d > v, "high")
    least = None
    for i, (a, b) in x.items():
        p, z, _ = diag[q[i]]
        score = (p * a * a - z * b * b) * 100000
        for j, w in rows[i]:
            if j >= n:
                score -= 100000 * w * (a - b) * flow.get(j, 0)
            elif j in x:
                u, v = x[j]
                pair = {i, j}
                shared = pair == {0, 4} or (
                    len(pair & {3, 7}) == 1 and not (pair & {104, 349})
                )
                score -= (rho if shared else 100000) * w * (a * u - b * v)
        verify(score > 0, trial, i, score)
        k = score * 10**12 // (100000 * unit * a * a)
        least = k if least is None else min(least, k)
    print(s, cut, mode, gap, len(x), len(flow), least, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("width", type=int, choices=[36, 41])
    p.add_argument("graph", type=Path)
    p.add_argument("--data", type=Path)
    args = p.parse_args()
    idx = anchor_ids()
    outputs = interferences(idx)
    cycles(idx)
    data = load(args.graph, args.width)
    print("sector cut nu floor #low #high slack_floor_x1e12")
    for trial, pairs in weights(args.width, args.data):
        direct(data, args.width, trial, pairs, outputs)
    print("PASS", args.width, "integer high inflows and characteristic polynomials")


if __name__ == "__main__":
    main()
