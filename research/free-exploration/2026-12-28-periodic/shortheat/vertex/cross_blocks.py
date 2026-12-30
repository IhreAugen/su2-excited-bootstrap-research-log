"""Direct contractions on the raising kernel. Independent clusters and
matrix forms. Signs of symmetric pivots by fraction-free elimination.
"""

from collections import Counter
from itertools import groupby
from functools import lru_cache, cache
from math import lcm
from pathlib import Path
import gzip
import sys
from cross_local import R, Z, need, top, identity, polar


@cache
def unpack(k):
    raw, x = divmod(k, 18)
    word = raw // 144
    a = tuple(map(int, str(word)))
    B, H = top(a)
    return x, word, H.nrows(), raw


@cache
def form(key):
    if key < 0:
        B, H = top(tuple(map(int, str(-key))))
        return H, 1
    a, H, M = polar(key)
    S, t = (R(H) * M).numer_denom()
    need(S == S.transpose() and t > 0)
    return S, int(t)


@lru_cache(8000)
def tensor(key):
    if len(key) == 1:
        return form(key[0])
    A, c = tensor(key[:-1])
    B, d = form(key[-1])
    row = B.tolist()
    n = A.nrows() * B.nrows()
    return Z(
        n, n, [x * y for a in A.tolist() for b in row for x in a for y in b]
    ), c * d


@lru_cache(28000)
def gain(key):
    H, h = tensor(tuple(-(i // 144) if i > 0 else i for i in key))
    C, d = tensor(key)
    need(h == 1)
    return d * H - C, d


def sectors(path, cap, keep):
    with open(path, "rb") as f:
        for i, arcs in groupby(
            (list(map(int, s.split())) for s in f), key=lambda row: row[0]
        ):
            if not keep(i):
                continue
            dims = {}
            leg = {}
            steps = []
            for u, v, w, *keys in arcs:
                split = {}
                for code in keys:
                    x, word, d, raw = unpack(code)
                    need(x not in split)
                    if d > 1:
                        dims[x] = d
                        leg[x] = word
                        split[x] = raw
                if split:
                    steps.append((v, w, split))
            groups = []
            total = 1
            for x in sorted(dims, key=lambda u: (dims[u], u)):
                if not groups or total * dims[x] > cap:
                    groups.append([])
                    total = 1
                groups[-1].append(x)
                total *= dims[x]
            labels = {x: k for k, g in enumerate(groups) for x in g}
            parts = [[] for _ in groups]
            for j, w, split in steps:
                hit = {labels[x] for x in split}
                for k in hit:
                    p = tuple(split.get(x, -leg[x]) for x in groups[k])
                    parts[k].append((j, w, len(hit), p))
            for g, part in zip(groups, parts):
                H, c = tensor(tuple(-leg[x] for x in g))
                need(c == 1)
                yield i, H, part


def certify(H, weight, vector, items):
    m = 1
    pieces = []
    for j, w, r, key in items:
        v = w * vector(j)
        need(v >= 0)
        if not v:
            continue
        C, t = gain(key)
        pieces.append((C, t * r, v))
        m = lcm(m, t * r)
    A = H * (-weight * m)
    for T, q, v in pieces:
        A += T * (v * (m // q))
    P, L, D, U = A.fflu()
    size = A.nrows()
    need(
        all(D[i, i] == U[i, i] * (U[i - 1, i - 1] if i else 1) for i in range(size)),
        "pivot scaling",
    )
    need(
        P == identity(size)
        and L == U.transpose()
        and all(U[i, i] > 0 for i in range(size)),
        "positive definite",
    )


def materials(z, raw, case, *, gradient=False, cut=60, checks=None):
    sys.path.insert(0, str(z / "cube60"))
    from check import setup, verify_raw
    from tempfile import TemporaryDirectory
    from fractions import Fraction as F
    from math import floor, ceil
    import json

    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        verify_raw(p, raw, None, checks=checks)
        setup(p, gradient=gradient, cut=cut)
        sys.path.insert(0, str(p))
        from alternate import audit, gram

        spec = json.loads((case / "case.json").read_text())
        print("alternative Gram", audit(spec, gram()), flush=True)
    with gzip.open(raw / "graph.txt.gz", "rb") as f:
        n, t, b, S = map(int, next(f).split())
        M = []
        Q = []
        for i in range(t):
            j, m, s, q, *rest = map(int, next(f).split())
            need(j == i and (q <= cut) == (j < n) and m > 0 and not s and q % 2 == 0)
            M.append(m)
            Q.append(q)
        rows = [[] for _ in range(n)]
        for _ in range(b):
            i, j, w = map(int, next(f).split())
            rows[i].append((j, w))
    face = rows[0][0][0]
    need(len(rows[0]) == 1)
    low = [i for i in range(1, n) if i != face]
    with gzip.open(case / "case.gz", "rt") as f:
        X = [0] * t
        Y = X.copy()
        for i, pair in zip(low, f.read().split(), strict=True):
            a, d = map(int, pair.split(":"))
            need(0 <= d <= a and a > 0)
            X[i] = a
            Y[i] = d
    lam = F(spec["lambda"])
    b = 24 * F(spec["upper"])
    supp = {int(k): F(v, 10**7) for k, v in spec["support_1e7"].items()}
    need(0 < lam < F(3, 2) and set(Q) == set(supp) | {0} and min(supp.values()) > 0)
    P = {q: (F(q, 4) + b - v) / lam for q, v in supp.items()}
    if gradient:
        L = {q: (F(q, 4) + 24 * F("0.50792")) / F("1.9") for q in supp}
    else:
        L = {q: F(2, 3) * (F(q, 4) + 24 * F("0.30931")) for q in supp}
    need(min(P[q] - L[q] for q in supp if q > cut) > 0 and cut + 2 in supp)
    # Same integer weights, now tested directly with unreduced denominators.
    for i in low:
        for j, w in rows[i]:
            if j >= n:
                r = w * M[i]
                need(not r % M[j], "multiplicity")
                X[j] += (r // M[j]) * (X[i] - Y[i])
    for j in range(n, t):
        v = X[j]
        if v:
            q = Q[j]
            d = S * (P[q] - L[q])
            u = 1 + v // floor(d)
            need(d * u > v, "high")
            X[j] = Y[j] = u
    num = {q: floor(S * P[q]) for q in P}
    den = {q: ceil(S * L[q]) for q in L}
    rawscore = {
        i: num[Q[i]] * X[i] ** 2
        - den[Q[i]] * Y[i] ** 2
        - sum(w * (X[i] * X[j] - Y[i] * Y[j]) for j, w in rows[i])
        for i in low
    }
    return X, Y, rawscore


def run(z, raw, case, cap, tape, *, gradient=False, cut=60, checks=None):
    X, Y, score = materials(z, raw, case, gradient=gradient, cut=cut, checks=checks)

    def keep(i):
        return i in score and score[i] <= 10000 * X[i] ** 2

    with gzip.open(case / "target.gz", "rb") as f:
        claims = iter(map(int, f.read().split()))
    values = score.copy()
    cnt = Counter()
    for i, H, items in sectors(tape, cap, keep):
        g = next(claims)
        need(g >= 0)
        w = 1000 * g * X[i] ** 2
        certify(H, w, lambda j: X[i] * X[j] - Y[i] * Y[j], items)
        cnt[H.nrows()] += 1
        values[i] += w
    need(next(claims, None) is None and min(values.values()) > 0, "rows")
    print(
        "strict Gram pivots",
        sum(k * v for k, v in cnt.items()),
        "groups",
        sum(cnt.values()),
        "dimensions",
        sorted(cnt.items()),
        flush=True,
    )


if __name__ == "__main__":
    from tape import verify
    from cross_local import compare

    raw, tape, case = map(Path, sys.argv[1:])
    verify("C", tape)
    compare(tape)
    run(Path(__file__).resolve().parents[1], raw, case, 32, tape)
