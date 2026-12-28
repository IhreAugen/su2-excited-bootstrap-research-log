"""Floating-point diagnostic without a half-shift. No proof depends on this search."""

import sys
from pathlib import Path
from math import log, expm1

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "separate"))
from design import BIG, LN2, T, h, rate, increment, schedule  # noqa: E402
from math import prod  # noqa: E402
from itertools import combinations_with_replacement  # noqa: E402


def sharp(p, q, d):
    # solve B_p using fixed point then Newton in x=exp(-t)
    valid = d < (p - 1) * LN2
    a = np.where(valid, d, 0.0)
    c = np.minimum(0.999, np.expm1(a / p))
    for i in range(13):
        y = c ** (p - 1)
        c = np.minimum(
            0.99999999,
            c + (a - p * np.log1p(c) + np.log1p(c * y)) * (1 + c) * (1 + y * c) / (p * (1 - y)),
        )
    return np.where(valid, q * np.log1p(c**p) - np.log1p(c ** (p * q)), BIG)


def gap(K, H):
    try:
        return increment(K, H)[0]
    except ArithmeticError:
        return 2.0e5


base = (3, 3, 3)


def before(a, b):
    return all(x <= y for x, y in zip(a, b))


def aligned(a, b):
    for x in set(a):
        r = list(a)
        r.remove(x)
        for y in set(b):
            s = list(b)
            s.remove(y)
            if r == s and x < y:
                return x, y, r


def build(s, sides, radius=3, diag=False):
    cost = {}
    H = {}
    D = {}

    def V(a, b):
        return prod(b) / prod(a)

    def calc(b):
        if b == base:
            H[b] = h(-T * log(expm1(s)) * (1 - 1e-10))
            cost[b] = {None: s * T, b: T * 0}
            D[b] = {b: 0}
            return
        rows = [a for a in H if before(a, b) and b[0] <= a[0] * 5]
        pre = [a for a in rows if aligned(a, b) is not None]
        heat = 0 * T + BIG
        cost[b] = {b: 0 * T}
        D[b] = {b: 0}
        for a in reversed(pre):
            old, new, rem = aligned(a, b)
            coeff = new / old
            best = 0 * T + BIG
            for anc, raw in cost[a].items():
                x = anc[0] if anc else 2
                if x >= old or old > 5 * x:
                    continue
                best = np.minimum(best, sharp(old / x, coeff, raw))
            mu = gap(best, coeff * H[a])
            # track all the predecessors ending in this step
            for j, t in cost[a].items():
                if j and b[0] > 5 * j[0]:
                    continue
                cost[b][j] = np.minimum(cost[b].get(j, BIG), coeff * t + best)
                if j:
                    D[b][j] = min(D[b].get(j, BIG), coeff * D[a][j] + mu)
        # try joint cooling
        for a in reversed(rows):
            if a not in cost[b]:
                continue
            c = V(a, b)
            if D[b][a] < 10:
                d = gap(cost[b][a], c * H[a])
                D[b][a] = min(D[b][a], d)
            t = H[a] * c + T * D[b][a]
            heat = np.minimum(heat, t)
            cost[b][a] = np.minimum(cost[b][a], t)
        # Update by previously bounded first pressure
        if base in D[b]:
            cost[b][None] = np.minimum(cost[b].get(None, BIG), T * (D[b][base] + s * V(base, b)))
        H[b] = np.minimum(heat, h(T * np.maximum.accumulate(rate(heat))))
        if diag and b[0] == b[-1]:
            print("cube", b, max(rate(H[b])), min(H[b]), flush=True)

    for n, top in enumerate(sides):
        for a, b in combinations_with_replacement(sides[max(0, n - radius) : n + 1], 2):
            calc((a, b, top))
        c = (top,) * 3
        if min(H[c]) > 0.6:
            break
        if max(rate(H[c])) > 7 and top > 4:
            break
    return max(rate(H[c])), c[0], H, D, cost


if __name__ == "__main__":
    from time import time

    for r0 in [1, 2, 3]:
        for s in [0.00879, 0.009, 0.01, 0.012, 0.015, 0.02]:
            t = time()
            r, x, *_ = build(s, schedule(6, 9, 1.43, 180), r0, diag=s == 0.009)
            print(r0, s, r, x, round(time() - t, 2), flush=True)
