"""Floating candidates for a high-energy support. No floating test enters the proof."""

import sys
import numpy as np
from scipy.sparse import csr_matrix, diags
from functools import cache
from support22 import graph, parameters, verify, STAR, BETA, corners, UNIT
from rebuild import pack
from pathlib import Path


@cache
def blocks():
    scale, m, q, rows, active = graph()
    n = len(rows)
    i, j, v = zip(*[(i, j, t) for i in active for j, t in rows[i].items()], strict=True)
    a = csr_matrix((np.asarray(v) / scale, (i, j)), shape=(n, len(q)))[active, :]
    h = np.array(q) / 4
    K = a[:, active]
    U = a[:, n:]
    reverse = diags(1 / np.array(m[n:])) @ U.T @ diags(np.array(m, dtype=float)[active])
    return h[active], h[n:], K, U, reverse.tocsr()


@cache
def grouped():
    scale, m, q, rows, active = graph()
    n = len(rows)
    ids = np.zeros(len(q), dtype=int) - 1
    ids[active] = np.arange(len(active))
    ids[n:] = np.arange(len(active), len(active) + len(q) - n)
    records = [
        (ids[i], ids[j], 8 * i + x, p, a, b)
        for i in active
        for j, x, p, a, b in corners()[i]
        if ids[j] >= 0
    ]
    i, j, x, p, a, b = np.array(records).T
    sites, ix = np.unique(x, return_inverse=True)
    return i, j, ids[sites // 8], ix * 3 + p, a / (scale * UNIT), b / (scale * UNIT)


def reduction(x, y, z):
    i, j, rows, p, a, b = grouped()
    xx = np.r_[x, z]
    yy = np.r_[y, z]
    w = x[i] * xx[j] - y[i] * yy[j]
    d = np.bincount(p, w * (a - b), minlength=len(rows) * 3).reshape(-1, 3)
    trace = np.bincount(p // 3, w * (a + b), minlength=len(rows))
    spread = np.sqrt(np.maximum(0, 1.5 * (d * d).sum(1) - 0.5 * d.sum(1) ** 2))
    return np.bincount(rows, 0.5 * (trace - spread), minlength=len(x))


def run(key, search=False, polar=True):
    lam, a, g = map(float, key)
    h, v, K, U, reverse = blocks()
    P = h + 24 * a
    L = lam * (h + float(BETA)) / float(STAR)
    d = v + 24 * a - g * (v - 11) - lam * (v + float(BETA)) / float(STAR)
    if d.min() <= 0:
        if search:
            return float("inf")
        raise ArithmeticError("high row")
    G = U @ diags(lam**2 / d) @ reverse
    x = np.ones(len(h))
    y = x * 0.45
    factor = np.ones(len(h))
    for i in range(200 if search else 800):
        s = G @ (x - y)
        p, w = lam * (K @ x) + s, lam * (K @ y) + s
        if polar and (i % 8 == 0 or (not search and i > 125)):
            high = (reverse @ (x - y)) * (lam / d)
            earned = reduction(x, y, high)
            factor = np.clip(1 - lam * earned / np.maximum(p * x - w * y, 1.0e-7 * p * x), 0.1, 1.0)
        u = (factor * p + (0 if search else 1.0e-6)) / P
        z = np.minimum(u, (factor * w) / L)
        rho = u.max()
        dx = u / rho - x
        dy = z / rho - y
        x += dx * 0.5
        y += dy * 0.5
        if max(abs(dx).max(), abs(dy).max()) < (1.0e-8 if search else 1.0e-14):
            break
    if search:
        return rho
    return [(round(float(a) * 10**12), round(float(b) * 10**12)) for a, b in zip(x, y, strict=True)]


def seek(lam, g):
    lo, hi = 0, 0.2 * lam**2
    for _ in range(16):
        mid = (lo + hi) / 2
        if run((lam, mid, g), True) < 0.99996:
            hi = mid
        else:
            lo = mid
    return hi


def design(target):
    buf = []
    for key in parameters():
        pairs = run(key)
        print(*key, *verify(key, pairs), flush=True)
        buf.append(" ".join([*map(str, key), *(f"{a}:{b}" for a, b in pairs)]))
    pack(Path(target), ("\n".join(buf) + "\n").encode("ascii"))


if __name__ == "__main__":
    design(sys.argv[1])
