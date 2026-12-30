"""Raw A graph search, not a certificate."""

from pathlib import Path
from time import monotonic
from functools import cache
from array import array
import sys
from table import job, COUPLING, HEIGHT, WIDTH
from aggr import build, layout
import numpy as np
from scipy.sparse import csr_matrix
from pair_blocks import enumerate_pairs

t0 = monotonic()


def log(*args):
    print(*args, "t=%.2f" % (monotonic() - t0), flush=True)


@cache
def graph():
    with open(GRAPH, "rb") as f:
        n, N, E, scale = map(int, next(f).split())
        M = np.zeros(N, int)
        H = np.zeros(N, int)
        S = np.zeros(N, int)
        for i in range(N):
            j, m, s, q, _ = next(f).split(maxsplit=4)
            M[i] = int(m)
            H[i] = int(q)
            S[i] = int(s)
        a = array("i")
        b = array("i")
        v = array("q")
        for line in f:
            i, j, w = map(int, line.split())
            if WIDTH == 41 and S[i] > 1:
                continue
            a.append(i)
            b.append(j)
            v.append(w)
    log("A graph", n, N, len(a))
    return n, N, M, H, S, np.asarray(a), np.asarray(b), np.asarray(v) / scale


def setup(s, c, cap, angular=True, omit=()):
    n, N, M, H, S, src, J, W = graph()
    low = np.where((H[:n] > c) & (S[:n] == s))[0]
    flag = (S[src] == s) & (H[src] > c) & (H[J] > c)
    if omit:
        low = np.setdiff1d(low, omit)
        flag &= ~np.isin(src, omit) & ~np.isin(J, omit)
    field = flag & (J >= n)
    high = np.unique(J[field])
    ids = np.full(N, -1, np.int32)
    ids[low] = np.arange(len(low))
    ids[high] = np.arange(len(high)) + len(low)
    direct = flag & (J < n)

    def shared(i, j):
        return c == 0 and (
            {int(i), int(j)} == {0, 4}
            or ((i in (3, 7) or j in (3, 7)) and H[i] < 32 and H[j] < 32)
        )

    shares = np.array([shared(i, j) for i, j in zip(src[direct], J[direct])])

    def makek(rho):
        return csr_matrix(
            (
                W[direct] * np.where(shares, rho, 1.0),
                (ids[src[direct]], ids[J[direct]]),
            ),
            shape=(len(low),) * 2,
        )

    p = ids[src[field]]
    v = ids[J[field]] - len(low)
    u = W[field]
    U = csr_matrix((u, (p, v)), shape=(len(low), len(high)))
    R = csr_matrix(
        (u * M[src[field]] / M[J[field]], (v, p)), shape=(len(high), len(low))
    )
    if angular:
        items = layout(ids, cap, TAPE, set(low), skip=shared)
        saved = build(items)
    else:

        def saved(x, y, z):
            return np.zeros_like(x)

    log("set", s, c, len(low), len(high), int(shares.sum()))
    return low, high, ids, M[low], H[low] / 4, H[high] / 4, makek, U, R, saved


def threshold(x, y, ids, L):
    sites, arcs = enumerate_pairs()
    A = np.zeros((54, 54))
    D = np.zeros(54)
    for p, r, terms in arcs:
        for j, w in terms:
            k = ids[j]

            def z(i):
                a = ids[sites[i]]
                return (x[a] * x[k] - y[a] * y[k]) * w * 1e-9

            a = z(p)
            b = z(r)
            if a + b <= 0:
                continue
            g = a * b / (a + b)
            A[p, p] += g
            A[r, r] += g
            A[p, r] -= g
            A[r, p] -= g
            D[p] += a
            D[r] += b
    u = y[ids[sites]]
    C = np.outer(u, u) / (4 * L)
    a = 0.0
    b = 1.0
    for __ in range(18):
        t = (a + b) / 2
        if np.linalg.eigvalsh(A + t * C - (1 - t * t) * np.diag(D))[0] > 0:
            b = t
        else:
            a = t
    return b


def search(graph, spec, lam, b, m0, epsilon=0, beta=0, rho=None, *, improvements=()):
    low, high, ids, m, h, k, makek, U, R, saved = graph
    s, c, nu, old, rate = spec
    if rho is None:
        rho = rate / 1.0e5
    K = makek(rho)
    P = h + 4.47 - m0
    N = (h + 54 * b) / lam
    L = (k + 54 * b) / lam
    D = k + 4.47 - m0 - L
    if epsilon:
        r = 1 - epsilon
        q = k * 4
        z = 0.5
        w = epsilon**2 / beta
        h1 = 1 - r * r - w * (1 + z * z)
        h2 = 1 - r * r - 2 * w * z
        if improvements:
            h1 += (
                w
                * np.array(improvements, dtype=float)[
                    np.minimum(((q - WIDTH - 1) // 2).astype(int), 5)
                ]
            )
        C = np.array([1 / 6, 1 / 6, 1 / 6, 2 / 9, 2 / 7, 2 / 7])
        D += np.where(
            q < WIDTH + 13,
            h1 * L - h2 * q * C[np.minimum(((q - WIDTH - 1) // 2).astype(int), 5)],
            -beta * L,
        )
        eta = 1 - epsilon * (q < WIDTH + 13)
    else:
        eta = np.ones_like(D)
    if min(D) <= 0:
        return -1, None, None, None
    # Evaluate directly on the two residuals, high levels eliminated exactly.
    # Use sparse products for repeated solves on the much smaller low space.
    from scipy.sparse import diags

    flag = k < (WIDTH + 13) / 4
    G = (U @ diags(flag / D) @ R).tocsr()
    J = (U @ diags((~flag) / D) @ R).tocsr()
    lam1 = 1 - epsilon

    def calc(x, y):
        a = G @ (x - lam1 * y)
        b = J @ (x - y)
        return K @ x + a + b, K @ y + lam1 * a + b

    def delta(x, y):
        return saved(x, y, ((R @ x) - eta * (R @ y)) / D)

    x = np.ones(len(h))
    y = 0.6 * x
    factor = 1.0
    for it in range(540):
        p, w = calc(x, y)
        if it % 12 == 0:
            v = delta(x, y)
            factor = np.clip(1 - v / np.maximum(p * x - w * y, 1.0e-28), 0.001, 1.0)
        a = (p * factor + 1e-7) / P
        r = np.minimum(a, w * factor / N)
        peak = a.max()
        a /= peak
        r /= peak
        move = max(abs(a - x).max(), abs(r - y).max())
        x, y = 0.9 * a + 0.1 * x, 0.9 * r + 0.1 * y
        if it % 12 == 0 and move < 1.0e-13:
            break
    p, w = calc(x, y)
    v = delta(x, y)
    margin = P - N * (y / x) ** 2 - (x * p - y * w - v) / x**2
    a = int(np.argmin(margin))
    test = (
        threshold(x, y, ids, 54 * b / lam)
        if s == 0 and c == 0 and ids[3] >= 0 and ids[7] >= 0
        else 0.0
    )
    log(
        "spec",
        s,
        c,
        nu,
        "input",
        lam,
        b,
        m0,
        rho,
        epsilon,
        beta,
        "score",
        round(margin[a], 7),
        "rate",
        round(peak, 8),
        "iters",
        it,
        "worst",
        int(low[a]),
        "rho",
        round(test, 6),
        "gain",
        round(m @ v / (m @ x**2), 5),
    )
    return (
        margin[a],
        np.clip(1 - v / np.maximum(p * x - w * y, 1.0e-28), 0.001, 1.0),
        x,
        y,
    )


import gzip


def factors(path):
    last = None
    with (
        path.open("xb") as file,
        gzip.GzipFile(fileobj=file, filename="", mode="wb", mtime=0) as f,
    ):
        for i in range(13):
            spec, e, b = job(i)
            s, c, nu, m, rho = spec
            if last != (s, c):
                work = setup(s, c, 32)
                last = s, c
            score, ratio, x, y = search(
                work,
                spec,
                float(COUPLING),
                float(HEIGHT),
                m / 100000,
                e / 10000,
                b / 10000,
            )
            gain = np.maximum(0, np.floor(10**6 * (1 - ratio))).astype(int)
            log("penalty", i, int(gain.max()), int((gain > 0).sum()), len(gain))
            f.write((" ".join(map(str, gain)) + "\n").encode())


if __name__ == "__main__":
    from tape import verify
    from window_a import authenticate

    GRAPH, TAPE, path = map(Path, sys.argv[1:])
    verify("A", TAPE)
    authenticate(GRAPH, 41)
    factors(path)
