"""Condensed rational scalar costs and exact angular verification."""

from table import deleted, job, setup, need, DEN, WIDTH
from flow import high_neighbors, floors, factor
from lift_rows import included, read, special, check_blocks
from angular_fit import records
from pathlib import Path
from math import lcm
from collections import Counter
import sys
import gzip


def check(data, i, pairs, coefficients, *, projected=False, legacy_control=False):
    trial, e, b = job(i)
    s, c, nu, m, rho = trial
    need(
        0 < rho <= DEN
        and (nu < 0 or (s == 1 and c == 0 and 8 * rho * rho >= (8 - nu) * DEN**2)),
        "line",
    )
    unit, labels, rows, levels = data
    p, N, d = setup(i, levels)
    G = {q: 1 / (unit**2 * slope * 10000**2) for q, slope in d.items()}
    den = lcm(
        unit * DEN,
        10**6,
        *(v.denominator for v in G.values()),
        *(f(q).denominator for f in [p, N] for q in range(WIDTH + 1)),
    )
    V = {q: int(v * den) for q, v in G.items()}
    P = [int(p(q) * den) for q in range(WIDTH + 1)]
    L = [int(N(q) * den) for q in range(WIDTH + 1)]
    K = den // (unit * DEN)
    use = [u for u in included(labels, trial) if u not in deleted(i)]
    x = dict(zip(use, pairs, strict=True))
    margin = []
    before = []
    for k, (u, v) in x.items():
        q = labels[k][2]
        z = P[q] * u * u - L[q] * v * v
        for j, h, w in rows[k]:
            if j not in x:
                continue
            a, t = x[j]
            if h:
                eta = 10000 - e if h < WIDTH + 13 else 10000
                z -= V[h] * w * (10000 * u - eta * v) * (10000 * a - eta * t)
            else:
                z -= K * w * (rho if special(k, j, labels) else DEN) * (u * a - v * t)
        before.append(z * 10**12 // (den * u * u))
        z += coefficients[k] * (den // 10**6) * u * u
        margin.append(z * 10**12 // (den * u * u))
    if (s, c) == (0, 0) and rho < DEN:
        check_blocks(
            data,
            x,
            rho,
            DEN,
            N(0),
            projected=projected,
            bracket=(WIDTH == 44 and projected and not legacy_control),
        )
    print(
        *trial,
        e,
        b,
        len(x),
        min(margin),
        min(before),
        sum(t <= 0 for t in before),
        flush=True,
    )
    return min(margin) > 0


def propose(x, items, d, i, contribution):
    import numpy as np
    from crush import unity, point
    from math import floor

    A = np.zeros((d, d))
    for j, w, k, key in items:
        term = contribution(j)
        if term:
            A += w * term / k * (unity(d) - point(key))
    e = np.linalg.eigvalsh(A)[0] / (1000 * x[i][0] ** 2)
    need(e >= -1e-4, "eigen")
    return max(0, floor(e) - 1)


def prove(x, items, d, i, contribution, claim):
    from polars import eye, penalty

    goal = claim * 1000 * x[i][0] ** 2
    need(claim >= 0, "claim")
    if not claim:
        return
    terms = []
    den = 1
    for j, w, k, key in items:
        t = contribution(j)
        need(t >= 0)
        if not t:
            continue
        A, q = penalty(key)
        terms.append((A, k * q, t * w))
        den = lcm(den, k * q)
    B = eye(d) * (goal * den)
    for A, r, u in terms:
        B -= A * (u * (den // r))
    c = B.charpoly()
    need(c.degree() == d and min(c.coeffs()) >= 0, "matrix", i, claim)


def run(root, tape, path, claims, design):
    if design:
        from crush import pieces

        output = []
    else:
        from pieces import pieces

        with gzip.open(claims, "rt") as f:
            values = iter(map(int, f.read().split()))
    data = read(41, root)
    _, labels, _, _ = data
    flow = high_neighbors(root / "graph.txt", tape)
    n, scale, q, _ = flow
    need(n == len(labels) and data[0] == scale == 10**9)
    angular = list(pieces(32, tape))
    passed = True
    for idx, pairs in records(path):
        trial, e, b = job(idx)
        x = dict(zip(included(labels, trial), pairs, strict=True))
        cut = trial[1]
        coeff = Counter()
        cnt = tot = 0
        if idx < 13:
            high = floors(idx, x, flow)
            for i, d, items in angular:
                if i not in x:
                    continue

                def amount(j):
                    return factor(i, j, x, high, q, n, cut)

                if design:
                    g = propose(x, items, d, i, amount)
                    output.append(g)
                else:
                    g = next(values)
                    prove(x, items, d, i, amount, g)
                coeff[i] += g
                cnt += bool(g)
                tot += bool(g) * d
        print(idx, cnt, tot, end=" ")
        ok = check(data, idx, pairs, coeff)
        passed = passed and ok
    if design:
        with claims.open("xb") as f:
            f.write(
                gzip.compress((" ".join(map(str, output)) + "\n").encode(), mtime=0)
            )
    else:
        need(next(values, None) is None)
    need(passed, "nonpositive scalar row")
    print("candidate" if design else "PASS condensed rows and angle matrices")


if __name__ == "__main__":
    from tape import verify

    raw, tape, path, targets = map(Path, sys.argv[1:5])
    verify("A", tape)
    run(raw, tape, path, targets, "--design" in sys.argv)
