"""Re-evaluate all comparison forms, eliminating high vertices as exact rational numbers.

This route reads only forward bonds and orbit sizes. It does not build a
reverse table, round a high witness, or use the common scales of dominance.py.
"""

from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
import csv
import gzip

HERE = Path(__file__).resolve().parent


def demand(x, *msg):
    if not x:
        raise ValueError(msg)


def data():
    with gzip.open(HERE / "graph.txt.gz", "rt") as f:
        b, n, r, scale = map(int, next(f).split())
        heads = []
        for _ in range(n):
            i, k, z, e, _ = map(int, next(f).split()[:5])
            demand(i == len(heads) and ((0 < e <= 32) == (i < b)), "level")
            heads.append((k, z, e))
        arcs = [[] for _ in range(b)]
        for _ in range(r):
            i, j, w = map(int, next(f).split())
            arcs[i].append((j, w))
        demand(not f.read(), "trailing")
    return heads, arcs, scale


def check(view, r, name, goal, weights):
    heads, arcs, scale = view
    junction = len(arcs)

    def include(z, e):
        if name == "slope":
            return z == 0
        if name == "first":
            return z == 1
        return e > dict(other=6, bulk=12)[name]

    def factor(e):
        if e >= 33:
            return 1000
        if name == "first":
            return (1000 * e) // 33
        if (name == "other" and 40 * r <= 23) or (name == "bulk" and r * 2 <= 1):
            lhs, rhs = 4, 5
        else:
            lhs, rhs = 1, 2
        v = round(1000 * (e / 33) ** (lhs / rhs))
        while v**rhs * 33**lhs > 1000**rhs * e**lhs:
            v -= 1
        demand(v**rhs * 33**lhs <= 1000**rhs * e**lhs < (v + 1) ** rhs * 33**lhs, "integer root")
        return v

    # Divide through by r and measure all bonds in units 1/(scale*10^6).
    def diagonal(e):
        h = Q(e, 4)
        a = goal * h if name == "slope" else goal
        return scale * (
            10**6 * ((h - a) / r + r * Q(223, 50)) - (Q(10, 9) * h + Q(29229, 5000)) * factor(e) ** 2
        )

    factors = {e: factor(e) for _, _, e in heads}
    diag = {e: diagonal(e) for e in factors}
    demand(diagonal(34) > diagonal(33) > 0, "tail", name, r)
    small = [i for i, (_, s, e) in enumerate(heads[:junction]) if include(s, e)]
    w = dict(zip(small, weights, strict=True))
    back = defaultdict(int)
    rem = {}
    for i in small:
        k, _, q = heads[i]
        a = factors[q]
        total = 0
        for j, t in arcs[i]:
            if j >= junction:
                back[j] += k * t * (1000 - a) * 1000 * w[i]
            elif j in w:
                total += t * (10**6 - a * factors[heads[j][2]]) * w[j]
        rem[i] = diag[q] * w[i] - total
    # Group summands by high energy AND orbit size before rational division.
    low_bound = []
    for i in small:
        a = factors[heads[i][2]]
        blocks = defaultdict(int)
        for j, t in arcs[i]:
            if j >= junction:
                k, _, e = heads[j]
                blocks[e, k] += t * back[j]
        val = rem[i] - 1000 * (1000 - a) * sum(y / (k * diag[e]) for (e, k), y in blocks.items())
        demand(w[i] > 0 and val > 0, "negative", r, name, i)
        low_bound.append(val * r * 1000 // (scale * w[i]))
    return len(small), len(back), min(low_bound)


if __name__ == "__main__":
    view = data()
    print("R name low high_touched Schur_slack_floor_times_1e9")
    with (HERE / "parameters.csv").open() as p, gzip.open(HERE / "weights.txt.gz", "rt") as f:
        for x in csv.DictReader(p):
            for label in list(x)[1:]:
                raw, key, v, *tail = next(f).split()
                demand(label == key and Q(raw) == Q(x["R"]) and Q(v) == Q(x[key]), "target")
                print(raw, key, *check(view, Q(raw), key, Q(v), map(int, tail)), flush=True)
        demand(not f.read(), "end")
