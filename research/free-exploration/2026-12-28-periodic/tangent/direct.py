"""Reconstruct each reverse transition and test the full comparison, including high labels."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from math import lcm
import sys
import gzip

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "filters"))
from uncut import raw_graph, demand  # noqa: E402


def boundaries():
    """List parity vectors as sets of geometric links without bit masks."""
    sides = (2, 3, 3)
    points = list(product(*(range(n) for n in sides)))

    def link(v, d):
        return 3 * points.index(v) + d

    def step(x, k):
        return tuple((v + (j == k)) % sides[j] for j, v in enumerate(x))

    sets = {3: [], 7: []}
    for v in points:
        for i, j in combinations(range(3), 2):
            sets[7 if i else 3].append(
                frozenset([link(v, i), link(v, j), link(step(v, i), j), link(step(v, j), i)])
            )
    all_faces = sets[3] + sets[7]
    demand((len(sets[3]), len(sets[7])) == (36, 18), "face counts")
    demand(all(len(p) == 4 for p in all_faces), "nondegenerate")
    distinct = {frozenset(), *all_faces, *(x ^ y for x, y in combinations(all_faces, 2))}
    demand(
        len(distinct) == 1486 and all(sum(e in p for p in all_faces) == 4 for e in range(54)),
        "parities",
    )
    return sets


def initial(path):
    sets = boundaries()
    with Path(path).open() as f:
        next(f)
        for _ in range(8):
            i, m, s, q, n, *edges = map(int, next(f).split())
            if i in sets:
                demand(
                    s == 0 and q == 12 and m == len(sets[i]) and n == 4 and frozenset(edges) in sets[i],
                    "orbit",
                    i,
                )


def check(data, pairs, skip, b):
    scale, m, level, charge, edges = data
    R = Q(177, 250)
    nb = len(edges)

    def diag(q):
        h = Q(q, 4)
        return (h + Q(4469, 1000) * R**2 - b) / R, (h + 54 * Q(901013, 10**7)) * Q(200, 207)

    tab = [diag(q) for q in range(max(level) + 1)]
    d = lcm(scale, *(k.denominator for row in tab for k in row))
    mul = d // scale
    P = [int(p * d) for p, w in tab]
    W = [int(w * d) for p, w in tab]
    demand(P[38] - W[38] > P[37] - W[37] > 0, "slope")
    x = [0] * len(m)
    y = x.copy()
    ids = [i for i in range(1, nb) if i != skip]
    demand((m[0], level[0]) == (9, 6) and level[skip] == 12 and not charge[skip], "omitted")
    for i, pair in zip(ids, pairs, strict=True):
        x[i], y[i] = map(int, pair.split(":"))
        demand(0 < x[i] and 0 <= y[i] <= x[i], "ratio")
        for j, c in edges[i]:
            if j < nb:
                continue
            v, r = divmod(m[i] * c, m[j])
            demand(v > 0 and not r, "reverse edge")
            x[j] += v * mul * (x[i] - y[i])
    high = 0
    for j in range(nb, len(m)):
        if x[j]:
            diff = P[level[j]] - W[level[j]]
            y[j] = x[j] // diff + 1
            demand(y[j] * diff > x[j], "high balance")
            x[j] = y[j]
            high += 1
    floor = None
    for i in ids:
        s = P[level[i]] * x[i] ** 2 - W[level[i]] * y[i] ** 2
        s -= mul * sum(c * (x[i] * x[j] - y[i] * y[j]) for j, c in edges[i])
        demand(s > 0, "row", i)
        value = s * R * 10**12 // (d * x[i] ** 2)
        floor = value if floor is None else min(floor, value)
    print(skip, b, len(ids), high, floor, flush=True)


def main(path):
    initial(path)
    data = raw_graph(path)
    print("index threshold low_rows high_rows floor_x1e12")
    with gzip.open(ROOT / "pairs.gz", "rt") as f:
        for (i, z), row in zip([(7, 121), (3, 135)], f, strict=True):
            r, j, b, *pairs = row.split()
            demand((Q(r), int(j), Q(b)) == (Q(177, 250), i, Q(z, 100)), "spec")
            check(data, pairs, i, Q(b))


if __name__ == "__main__":
    main(sys.argv[1])
