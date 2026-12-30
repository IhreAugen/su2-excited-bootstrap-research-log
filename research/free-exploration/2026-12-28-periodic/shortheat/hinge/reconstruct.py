"""Rebuild the 24x24 charged form by the oriented sweep and check a
rank-one extension. Independently certify the modified bulk graph."""

from fractions import Fraction as F
from math import isqrt
from collections import Counter
from itertools import product, islice
from pathlib import Path
import sys, gzip
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
Z = HERE.parent
sys.path[:0] = [str(Z / "smallbox"), str(Z / "vertex")]
from inputs import FACES, LEGS, MAPS, local
from other import certify_case, need
from flux_buckets import meta


def transfers():
    # Start from every normalized plaquette. The four new legs are
    # inserted by highest-weight contractions at their respective vertices.
    for i, (start, _) in enumerate(FACES):
        for j, (boundary, vertices) in enumerate(FACES):
            if i == j:
                continue
            for change in product(*[(-1, 1) if a in start else (1,) for a in boundary]):
                norm = F(1, 4)
                nextword = Counter(start)
                for r, (a, v) in enumerate(zip(boundary, vertices, strict=True)):
                    b = boundary[r - 1]
                    rest = tuple(
                        sorted(int(z in start) for z in LEGS[v] if z not in (a, b))
                    )
                    n = int(a in start)
                    k = int(b in start)
                    norm *= local(n, k, change[r], change[r - 1], rest) * F(
                        n + 1, n + 1 + change[r]
                    )
                    nextword[a] += change[r]
                if not norm:
                    continue
                word = bytes(sorted(nextword.elements()))
                w = isqrt((norm.numerator * 10**18 - 1) // norm.denominator) + 1
                need((w - 1) ** 2 < norm * 10**18 <= w**2)
                yield i, j, word, w


def assemble(raw, info, case):
    n, N, m, q, flux = info
    words = list(transfers())
    src = bytes(sorted(FACES[0][0]))
    wanted = {t for i, j, t, w in words} | {src}
    labels = {}
    with (raw / "graph.txt").open("rb") as f:
        next(f)
        for line in islice(f, n):
            a, _, kind, h, key = line.split(maxsplit=4)
            if kind != b"0" or int(h) > 28:
                continue
            rep = bytes(map(int, key.split()[1:]))
            for table in sum(MAPS, []):
                u = bytes(sorted(rep.translate(table)))
                if u in wanted:
                    need(labels.setdefault(u, int(a)) == int(a))
    need(len(labels) == len(wanted))
    root = labels[src]
    targets = set(labels.values())
    vals = {}
    with gzip.open(case / "weights.gz", "rb") as f:
        for i in range(n):
            if flux[i] or q[i] == 0:
                continue
            row = next(f)
            if i in targets:
                vals[i] = tuple(map(int, row.split()))
        need(not f.read())
    x, y = vals[root]
    costs = [[0] * 24 for _ in range(24)]
    sums = Counter()
    for i, j, key, w in words:
        p = labels[key]
        a, b = vals[p]
        costs[i][j] += w * (a * x - b * y)
        sums[p] += w
    deg = list(map(sum, costs))
    need(min(deg) > 0 and len(set(deg)) == 1)
    bound = fmpz_mat(
        [
            [
                (2 * 724**2 - 10**6) * deg[i] * int(i == j)
                + 10**6 * (deg[i] - costs[i][j])
                for j in range(24)
            ]
            for i in range(24)
        ]
    )
    need(bound == bound.transpose())
    for k in range(1, 25):
        need(fmpz_mat([row[:k] for row in bound.tolist()[:k]]).det() > 0)
    print(
        "oriented products, distinct targets, rank-one pivots",
        len(words),
        len(wanted) - 1,
        24,
        flush=True,
    )
    edges = {}
    for p, z in sums.items():
        need(z % m[root] == z % m[p] == 0)
        edges[root, p] = z // m[root]
        edges[p, root] = z // m[p]
    return root, edges


def compare(base, work, p, edges):
    removed = set(edges)
    with (base / "b0").open("rb") as old, (work / "b0").open("rb") as new:
        for a, b in zip(old, new, strict=True):
            if a == b:
                continue
            i, j, w = map(int, a.split())
            k, l, v = map(int, b.split())
            need(
                (k, l) == (i, j)
                and edges[i, j] == w
                and (v - 1) * 250 < 181 * w <= 250 * v
            )
            removed.remove((i, j))
    need(not removed)
    count = 0
    with (base / "p0").open("rb") as old, (work / "p0").open("rb") as new:
        for a, b in zip(old, new, strict=True):
            if a == b:
                need(p not in map(int, a.split(None, 2)[:2]))
            else:
                i, j, w, *s = map(int, a.split())
                k, l, v, *t = map(int, b.split())
                need(
                    (i, j) in edges
                    and j == p
                    and [i, j, s] == [k, l, t]
                    and v * 250 <= 181 * w < (v + 1) * 250
                )
                count += 1
    print("modified scalar and angular entries", len(edges), count, flush=True)


def main():
    raw, base, work = map(Path, sys.argv[1:4])
    n, N, m, flux, q = meta(base)
    info = n, N, m, q, flux
    case = Path(sys.argv[4]) if len(sys.argv) > 4 else HERE / "cert"
    p, edges = assemble(raw, info, case)
    compare(base, work, p, edges)
    certify_case(work, info, 0, 0, F(126862, 100000), case)


if __name__ == "__main__":
    main()
