"""Rebuild the scalar forms in a second order and use independent
Gram matrices, from the kernel of the total raising operator.
"""

from array import array
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from contextlib import ExitStack
import sys, gzip

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "vertex"))
from cross_blocks import sectors, certify
from cross_local import need
from weights import claims


def prepare(raw, work):
    # Compare each filtered row byte for byte with the original.
    sz = array("H")
    q = array("B")
    kinds = array("B")
    with (raw / "graph.txt").open("rb") as f, ExitStack() as ctx:
        n, N, num, S = map(int, next(f).split())
        need(S == 10**9)
        for i in range(N):
            a, b, c, d, _ = next(f).split(maxsplit=4)
            need(int(a) == i)
            sz.append(int(b))
            q.append(int(d))
            kinds.append(int(c).bit_count())
        need(max(q[:n]) == 60 and min(q[n:]) == 62)
        for name, source in [
            ("b", f),
            ("p", ctx.enter_context((raw / "pc.txt").open("rb"))),
        ]:
            pieces = [
                ctx.enter_context((work / f"{name}{s}").open("rb")) for s in range(4)
            ]
            for line in source:
                i = int(line.split(None, 1)[0])
                need(line == next(pieces[kinds[i]]))
            need(all(not z.read(1) for z in pieces))
    print("checked all split edges and polar terms", flush=True)
    return n, N, sz, q, kinds


def certify_case(work, info, s, cutoff, value, case):
    n, N, m, q, sector = info
    S = 10**9
    Q = set(q)
    # Write ell/S^0 as (25000*q + 24*50792)/190000.
    ell = {e: (25000 * e + 24 * 50792) for e in Q}
    B = {e: (ell[e] * S + 189999) // 190000 for e in Q}
    T = {e: (2 + F(e, 4) - value) * S for e in Q}
    A = {e: v.numerator // v.denominator for e, v in T.items()}
    V = {e: (T[e] - F(ell[e] * S, 190000)) // 1 for e in Q if e > 60}
    need(min(V.values()) > 0 and V[62] == min(V.values()))
    left = [i for i in range(n) if sector[i] == s and q[i] > cutoff]
    X = [0] * N
    Y = [0] * N
    with gzip.open(case / "weights.gz", "rt") as f:
        for i in left:
            X[i], Y[i] = map(int, next(f).split())
            need(X[i] > 0 and 0 <= Y[i] <= X[i])
        need(not f.read())
    # First sum the flux entering each high label, then check both
    # the high rows and the complete directed low diagonal.
    path = work / f"b{s}"
    with path.open("rb") as f:
        for row in f:
            i, j, w = map(int, row.split())
            if j >= n:
                X[j] += (X[i] * m[i] - Y[i] * m[i]) * w
    hits = 0
    for j in range(n, N):
        if X[j]:
            den = m[j] * V[q[j]]
            t = (X[j] + den) // den
            need(0 < den * t - X[j] <= den)
            X[j] = Y[j] = t
            hits += 1
    R = [0] * n
    L = [0] * n
    with path.open("rb") as f:
        for row in f:
            i, j, w = map(int, row.split())
            R[i] += w * X[j]
            L[i] += w * Y[j]
    score = {
        i: X[i] * (A[q[i]] * X[i] - R[i]) + Y[i] * (L[i] - B[q[i]] * Y[i]) for i in left
    }
    keep = {i for i in left if score[i] <= 10000 * X[i] ** 2}
    print(
        "independent rows",
        s,
        cutoff,
        value,
        len(left),
        hits,
        sum(v <= 0 for v in score.values()),
        flush=True,
    )
    with gzip.open(case / "target.gz", "rb") as f:
        gains = iter(map(int, f.read().split()))
    seen = Counter()
    unused = 0
    for i, G, arcs in sectors(work / f"p{s}", 32, keep.__contains__):
        a = next(gains)
        need(a >= 0)
        if a == 0:
            # Nonnegative individual polar defects need no strict pivot.
            unused += 1
            continue
        h = 1000 * a * X[i] ** 2
        certify(G, h, lambda j: X[j] * X[i] - Y[j] * Y[i], arcs)
        score[i] += h
        seen[G.nrows()] += 1
    need(next(gains, None) is None and min(score.values()) > 0)
    bound = min((score[i] * 1000 // (X[i] ** 2), i) for i in left)
    print(
        "strict pivots",
        sum(d * z for d, z in seen.items()),
        "groups",
        sum(seen.values()),
        "unused",
        unused,
        "min",
        bound,
        flush=True,
    )


if __name__ == "__main__":
    raw, work = map(Path, sys.argv[1:3])
    info = prepare(raw, work)
    for args in claims(sys.argv[3:]):
        certify_case(work, info, *args)
