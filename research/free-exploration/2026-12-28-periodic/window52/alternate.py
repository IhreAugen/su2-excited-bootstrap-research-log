"""Alternate pressure verification. No rounding of high weights, no floating arithmetic."""

import sys
import gzip
import json
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Mat

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent / "cube2"))
from crosscheck import check, local_min, gram, exact, COLS  # noqa: E402


def geometry():
    with gzip.open(BASE / "graph.txt.gz", "rt") as inp:
        k, n, t, den = map(int, next(inp).split())
        m = []
        q = []
        for i in range(n):
            j, a, c, h, w, *_ = map(int, next(inp).split())
            check(i == j and c == 0 and h % 2 == 0 and (h <= 52) == (i < k), "label")
            m.append(a)
            q.append(h)
        R = [[] for _ in range(k)]
        for _ in range(t):
            i, j, b = map(int, next(inp).split())
            R[i].append((j, b))
        check(not inp.read(), "end graph")
    (plate,) = R[0]
    active = sorted(set(range(k)) - {0, plate[0]})
    details = [[] for _ in R]
    with gzip.open(BASE / "corners.gz", "rt") as f:
        for line in f:
            i, j, t, h, *data = map(int, line.split())
            while data:
                x, p, s, *data = data
                # Independent bound sqrt(2/3) <= 816497/1000000.
                v = t * (12 // h)
                if s == 0:
                    a, b = v * 1000000, 0
                elif s == -2:
                    a, b = 0, v * 1000000
                else:
                    a, b = 0, v * 183503
                check(s in (-2, 0, 2) and 3 * 816497**2 >= 2 * 10**12, "polar")
                details[i].append((j, x, p, a, b))
    return active, den, m, q, R, details


def rows(case, meta):
    active, den, m, q, R, details = meta
    k, n = len(R), len(m)
    lam, b = [F(case[t]) for t in ("lambda", "upper")]
    S = {int(i): F(z, 10**7) for i, z in case["support_1e7"].items()}
    check(min(S.values()) > 0 and set(S) == set(q) - {0}, "levels")
    check(0 < lam < F(3, 2) and b > 0, "reference")
    with gzip.open(BASE / "106.gz", "rt") as inp:
        pairs = inp.read().split()
    V = {s: (F(s, 4) + 24 * b - S[s]) * den / lam for s in S}
    L = {s: (F(s, 4) + 24 * F(30931, 100000)) * den * 2 / 3 for s in S}
    check(all(V[s] > L[s] for s in S if s > 52), "high pivots")
    check((F(54, 4) + 24 * b) * den / lam > L[54], "infinite tail")
    d = {s: 1 / (V[s] - L[s]) for s in set(q[k:])}
    h = lcm(*(v.denominator for v in d.values()))
    D = {s: int(h * v) for s, v in d.items()}
    x = [0] * n
    y = x.copy()
    for i, pair in zip(active, pairs, strict=True):
        x[i], y[i] = map(int, pair.split(":"))
        check(x[i] > 0 and 0 <= y[i] <= x[i], "positive")
        for j, b in R[i]:
            if j >= k:
                v, rem = divmod(m[i] * b, m[j])
                check(not rem, "integral")
                x[j] += D[q[j]] * v * (x[i] - y[i])
        x[i] *= h
        y[i] *= h
    y[k:] = x[k:]
    count = 0
    low = []
    for i in active:
        polar = {}
        for j, pos, p, a1, b1 in details[i]:
            w = x[i] * x[j] - y[i] * y[j]
            t = polar.setdefault(pos, [[0, 0, 0], [0, 0, 0], 0])
            t[0][p] += w * a1
            t[1][p] += w * b1
            t[2] += w * (a1 + b1)
        gain = sum(local_min(x) for x in polar.values())
        room = (
            V[q[i]] * x[i] ** 2
            - L[q[i]] * y[i] ** 2
            - sum(b * (x[i] * x[j] - y[i] * y[j]) for j, b in R[i])
        )
        count += room <= 0
        room += F(gain, 12 * 10**6)
        check(room > 0, "support", i)
        low.append(room * lam * 10**12 // (den * x[i] ** 2))
    return count, min(low)


def audit(case, material):
    p, heat, N, H, W = material
    lam, b = [exact(case[n]) for n in ("lambda", "upper")]
    S = {int(i): Q(z, 10**7) for i, z in case["support_1e7"].items()}
    u = Mat([[Q(0)] + [Q(t, 10**9) for t in case["trial_1e9"]] + [Q(0)]])
    A = H + 24 * b * N - lam * W
    overlap = (u * W)[0, 0]
    check(overlap, "trial")
    price = Q(0)
    # Work with the whole projected residual norm. Subtract the
    # plaquette column only after taking the square at electric energy 3.
    for e in sorted({h for f in heat.values() for h, z in enumerate(f.coeffs()) if z and h}):
        h = Q(e, 4)
        r = u * (h + 24 * b)
        for j in range(1, 7):
            y = lam * u[0, j]
            r[0, j + 1] -= h * y
            for d in range(2, j + 1):
                r[0, j + 1 - d] -= p[d] * y
        D = Mat([[heat[i, j][e] for j in COLS] for i in COLS])
        c = (r * D * r.transpose())[0, 0]
        if e == 12:
            c -= (u * A)[0, 1] ** 2 / N[1, 1]
        check(c >= 0, "layer")
        check(e > 52 or e in S, "no low value", e)
        s = S.get(e, h + 24 * b - lam * (h + 24 * Q(30931, 100000)) * 2 / 3)
        check(s > 0, "diagonal")
        price += c / s
    top = (u * A * u.transpose())[0, 0]
    complement = Mat([[A[0, 0], (u * A)[0, 0]], [(u * A)[0, 0], top - price]])
    check(complement[0, 0] > 0 and complement.det() > 0, "two by two")
    return [
        int((x * 10**12).floor())
        for x in (
            abs(overlap),
            top - (lam * overlap) ** 2 / (24 * b),
            price,
            complement.det() / A[0, 0],
        )
    ]


if __name__ == "__main__":
    case = json.loads((BASE / "106.json").read_text())
    print("lambda rejected_without_polar min_slack projection room price slack (floor x1e12)")
    print(F(case["lambda"]), *rows(case, geometry()), *audit(case, gram()), flush=True)
