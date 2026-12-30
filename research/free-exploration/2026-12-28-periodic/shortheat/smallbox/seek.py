"""Suggest positive Schur weights for the all-sector cube. No certification."""

from pathlib import Path
from array import array
import sys, time
import numpy as np
from scipy.sparse import csr_matrix
from flux_buckets import meta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "vertex"))
from aggr import layout, build
from crush import point

stamp = time.monotonic()


def report(*args):
    print(*args, "t=%.3g" % (time.monotonic() - stamp), flush=True)


def read(work, s):
    n, N, m, k, q = meta(work)
    x = array("i")
    y = array("i")
    v = array("q")
    with (work / f"b{s}").open("rb") as f:
        for line in f:
            i, j, w = map(int, line.split())
            x.append(i)
            y.append(j)
            v.append(w)
    return (
        np.asarray(x),
        np.asarray(y),
        np.asarray(v) / 1e9,
        np.asarray(m, dtype=np.int32),
        np.asarray(q),
        np.asarray(k),
    )


def subset(data, sector, elim, cut=60):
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


def solve(problem, reduce, save, rounds=192):
    line = (1 / 1.9, 24 * 0.50792 / 1.9)
    origin = 2
    ids, low, high, m, h, hp, K, U, R = problem
    b0, b1 = line
    L = h * b0 + b1
    Lp = hp * b0 + b1
    lo = h + origin
    hi = hp + origin - Lp
    # Start near a localized weight if q is small.
    x = np.exp(-0.65 * (h - min(h)))
    y = x * 0.35
    E = min(hi) * 0.33
    f = 1
    for r in range(rounds):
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
    np.savez(save, x=x, y=y, m=E, minimal=min(m1))
    return E, min(m1)


def run(work, s, levels, rounds=192, cap=32):
    data = read(work, s)
    first = subset(data, s, 0)
    ids, low, high = first[:3]
    info = layout(ids, cap, work / f"p{s}")
    point.cache_clear()
    op = build(info)
    report("layout", len(info))
    for elim in levels:
        prob = first if elim == 0 else subset(data, s, elim)
        _, left, right = prob[:3]
        ix, iy = ids[left], ids[right] - len(low)
        if min(ix) < 0 or min(iy) < 0:
            raise ValueError("subset")

        def reduce(x, y, u):
            X = np.zeros(len(low))
            Y = np.zeros(len(low))
            U = np.zeros(len(high))
            X[ix] = x
            Y[ix] = y
            U[iy] = u
            return op(X, Y, U)[ix]

        a, b = solve(prob, reduce, work / f"s{s}q{elim}", rounds)
        report("candidate", s, elim, a, b)
        del prob


if __name__ == "__main__":
    for spec in sys.argv[2:]:
        k, *levels = map(int, spec.split(":"))
        run(Path(sys.argv[1]), k, levels)
