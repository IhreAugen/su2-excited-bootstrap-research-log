"""Preliminary scalar-only iteration for the neutral q<=60 subgraph of
the earlier q<=68 geometry. Diagnostic only. See failed.txt.
"""

import gzip, sys, numpy as np
from scipy.sparse import csr_matrix
from array import array
import time

stamp = time.monotonic()


def report(*args):
    print(*args, "t=%.3g" % (time.monotonic() - stamp), flush=True)


def load(path, cut):
    with gzip.open(path, "rb") as f:
        n, N, count, scale = map(int, next(f).split())
        m = np.empty(N, np.int32)
        q = np.empty(N, np.int32)
        s = np.empty(N, np.int32)
        for i in range(N):
            j, a, b, e, _ = next(f).split(maxsplit=4)
            m[i] = int(a)
            q[i] = int(e)
            s[i] = int(b).bit_count()
        x = array("i")
        y = array("i")
        v = array("q")
        valid = q <= cut
        for line in f:
            i, j, w = map(int, line.split())
            if valid[i]:
                x.append(i)
                y.append(j)
                v.append(w)
    report("size", n, N, len(x))
    return np.asarray(x), np.asarray(y), np.asarray(v) / scale, m, q, s


def subset(data, sector, elim, cut):
    x, y, w, m, q, s = data
    low = np.where((q > elim) & (q <= cut) & (s == sector))[0]
    ids = np.full(len(m), -1, np.int32)
    ids[low] = np.arange(len(low), dtype=np.int32)
    ll = (ids[x] >= 0) & (ids[y] >= 0)
    K = csr_matrix((w[ll], (ids[x[ll]], ids[y[ll]])), shape=(len(low), len(low)))
    lh = (ids[x] >= 0) & (q[y] > cut)
    high = np.unique(y[lh])
    ids[high] = np.arange(len(high), dtype=np.int32) + len(low)
    a, b, c = ids[x[lh]], ids[y[lh]] - len(low), w[lh]
    dims = len(low), len(high)
    U = csr_matrix((c, (a, b)), shape=dims)
    R = csr_matrix((c * m[low[a]] / m[high[b]], (b, a)), shape=dims[::-1])
    report("case", sector, elim, len(low), len(high), K.nnz, U.nnz)
    return ids, low, high, m[low].astype(float), q[low] / 4, q[high] / 4, K, U, R


def solve(
    problem,
    rounds=220,
    reduce=None,
    line=(1 / 1.9, 24 * 0.50792 / 1.9),
    origin=2,
    force=None,
    save=None,
):
    ids, low, high, m, h, hp, K, U, R = problem
    b0, b1 = line
    L = h * b0 + b1
    Lp = hp * b0 + b1
    lo = h + origin
    hi = hp + origin - Lp
    x = np.ones(len(low))
    y = x * 0.4
    # Start near a localized weight if q is small.
    x = np.exp(-0.65 * (h - min(h)))
    y = x * 0.35
    E = min(hi) * 0.33
    f = 1
    for r in range(rounds):
        if force is not None and r > rounds // 3:
            E = force
        X = K @ x
        Y = K @ y
        u = (R @ (x - y)) / (hi - E)
        z = U @ u
        p, g = X + z, Y + z
        if not r % 8 or r == rounds - 1:
            if reduce is not None:
                score = reduce(x, y, u)
                f = np.clip(1 - score / np.maximum(1e-36, x * p - y * g), 0.01, 1)
            m1 = lo - L * (y / x) ** 2 - (x * p - y * g) * f / x**2
            avg = m1 @ (x**2 * m) / ((x**2) @ m)
            if r % 48 == 0 or r == rounds - 1:
                report(
                    "step",
                    r,
                    round(E, 7),
                    round(avg, 7),
                    round(m1.min(), 7),
                    round(m1.max(), 5),
                    float(x.min()),
                )
            if r == rounds - 1:
                break
            E = np.clip(E + 0.65 * (avg - E), -0.2, min(hi) - 0.01)
        t = (f * p + 2e-16) / (lo - E)
        c = f * g / L
        clamp = c > t
        if np.any((lo - E - L)[clamp] <= 0):
            raise ValueError("clamp")
        t[clamp] = (
            np.broadcast_to(f, g.shape)[clamp] * (p[clamp] - g[clamp]) + 2e-16
        ) / (lo - E - L)[clamp]
        v = np.minimum(c, t)
        rho = max(t)
        x = 0.28 * x + 0.72 * t / rho
        y = 0.28 * y + 0.72 * v / rho
    if save:
        np.savez(save, x=x, y=y, m=E)
    return E, min(m1)


if __name__ == "__main__":
    cut = int(sys.argv[2])
    data = load(sys.argv[1], cut)
    for code in sys.argv[3:]:
        s, l = map(int, code.split(":"))
        prob = subset(data, s, l, cut)
        solve(prob)
