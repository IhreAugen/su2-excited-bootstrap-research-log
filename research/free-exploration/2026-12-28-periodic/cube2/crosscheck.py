"""Alternate support and pressure tests. No rounded high weights, no floating arithmetic."""

import csv
import gzip
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_poly as Polynomial

BASE = Path(__file__).resolve().parent
K = 7
COLS = range(8)


def check(test, *args):
    if not test:
        raise ValueError(args)


def geometry():
    with gzip.open(BASE / "graph.txt.gz", "rt") as inp:
        k, n, t, den = map(int, next(inp).split())
        m = []
        q = []
        for i in range(n):
            j, a, c, h, w, *_ = map(int, next(inp).split())
            check(i == j and c == 0 and h % 2 == 0 and (h <= 44) == (i < k), "label")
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


def local_min(triple):
    # Coordinates along two of the three normalized pairings, with
    # scalar product -1/2. 4 times the Gram matrix is G below.
    left, right, mixed = triple
    a, b, c = left
    d, e, f = right
    w = d + e + f
    # 4<Gv, Pv> for the three lines, represented by (2,-1),(-1,2),(-1,-1).
    u = 4 * w + 4 * (a - d) + (b - e) + (c - f)
    v = -2 * w - 2 * (a - d) - 2 * (b - e) + (c - f)
    z = 4 * w + (a - d) + 4 * (b - e) + (c - f)
    check(mixed == sum(left) + sum(right), "trace")
    # det(M-tG)=12t^2-12*mixed*t+det(M).
    delta = (6 * mixed) ** 2 - 12 * (u * z - v * v)
    check(delta >= 0 and u * z >= v * v, "determinant")
    floor = (6 * mixed - isqrt(delta) - int(isqrt(delta) ** 2 < delta)) // 12
    check(
        u >= 4 * floor and z >= 4 * floor and (u - 4 * floor) * (z - 4 * floor) >= (v + 2 * floor) ** 2,
        "pencil",
    )
    return floor


def rows(case, record, meta):
    active, den, m, q, R, details = meta
    k, n = len(R), len(m)
    lam, a, g = [F(case[t]) for t in ("lambda", "floor", "gain")]
    ll, aa, gg, *pairs = record.split()
    check((lam, a, g) == tuple(map(F, (ll, aa, gg))), "record")
    E = {s: F(s, 4) for s in set(q) | {46}}
    V = {s: (h + 24 * a - g * max(0, h - 11)) * den / lam for s, h in E.items()}
    L = {s: (h + 24 * F(30931, 100000)) * den * 2 / 3 for s, h in E.items()}
    check(V[46] > L[46] and g <= 1 - 2 * lam / 3, "infinite tail")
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


def exact(x):
    v = F(x)
    return Q(v.numerator, v.denominator)


def gram():
    T = defaultdict(Polynomial)
    for line in (BASE / "moments.txt").read_text().splitlines():
        a, b, c, r = line.split()
        i, j, e = int(a), int(b), int(c)
        T[i, j][e] = exact(r)
        T[j, i][e] = exact(r)
    p = [Q(0)] * 16
    one = Polynomial([1])
    for n in range(2, 15):
        vals = [T[i, n - i].derivative()(1) / 4 for i in range(1, 8) if 1 <= n - i <= 7]
        check(vals and all(v == vals[0] for v in vals), "anti-diagonal")
        p[n] = vals[0]
    check(p[2] == 2 and not any(p[1::2]), "even")
    heat = defaultdict(Polynomial)
    heat[0, 0] = one
    prev = {(0, 0): one}
    # Ordinary powers with factorials, rather than the Euler derivative.
    for degree in range(1, 8):
        current = defaultdict(Polynomial)
        for (u, v), old in prev.items():
            for (i, j), t in T.items():
                if t and u + i <= 7 and v + j <= 7:
                    current[u + i, v + j] += old * t
        current = {key: val / Q(degree) for key, val in current.items()}
        for key, val in current.items():
            heat[key] += val
        prev = current
    N = Mat([[heat[i, j](1) for j in COLS] for i in COLS])
    H = Mat([[heat[i, j].derivative()(1) / 4 for j in COLS] for i in COLS])

    # Recover W by applying W psi_j=h psi_{j+1}+sum p_d psi_{j+1-d}.
    def magnetic(i, j):
        if j == 7:
            return material(j, i) if i < 7 else Q(0)
        return material(i, j)

    def material(i, j):
        return H[i, j + 1] + sum(p[d] * N[i, j + 1 - d] for d in range(2, j + 2))

    W = Mat([[magnetic(i, j) for j in COLS] for i in COLS])
    check(W == W.transpose() and H == H.transpose() and N == N.transpose(), "symmetry")
    return p, heat, N, H, W


def audit(case, material):
    p, heat, N, H, W = material
    lam, L, b, a, g = [exact(case[n]) for n in ("lambda", "lower", "upper", "floor", "gain")]
    v = Mat([[Q(1)] + [exact(case["v" + str(i)]) for i in range(1, 8)]])
    u = Mat([[Q(0)] + [exact(case["u" + str(i)]) for i in range(1, 7)] + [Q(0)]])
    merit = (v * (lam * W - H - 24 * L * N) * v.transpose())[0, 0]
    A = H + 24 * b * N - lam * W
    overlap = (u * W)[0, 0]
    check(merit > 0 and overlap, "trial")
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
        price += c / (24 * (b - a) + g * max(0, h - 11))
    top = (u * A * u.transpose())[0, 0]
    complement = Mat([[A[0, 0], (u * A)[0, 0]], [(u * A)[0, 0], top - price]])
    check(complement[0, 0] > 0 and complement.det() > 0, "two by two")
    return [
        int((x * 10**12).floor())
        for x in (
            merit,
            abs(overlap),
            top - (lam * overlap) ** 2 / (24 * b),
            price,
            complement.det() / A[0, 0],
        )
    ]


if __name__ == "__main__":
    meta = geometry()
    material = gram()
    print("lambda rows_nonpositive_before_polar credit_slack_x1e12 trial abs_overlap room price slack")
    with (BASE / "bounds.csv").open() as inp, gzip.open(BASE / "support.gz", "rt") as f:
        for c, record in zip(csv.DictReader(inp), f, strict=True):
            print(F(c["lambda"]), *rows(c, record, meta), *audit(c, material), flush=True)
