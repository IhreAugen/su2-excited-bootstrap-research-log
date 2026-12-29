"""Adapt balance/original.py to 53/50. Check each active orbit against the uncondensed forward graph using integer weights."""

from fractions import Fraction as Q
from pathlib import Path
from math import lcm
import gzip
import sys
import json

D = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(D / "filters"), str(D / "tangent")]
from uncut import raw_graph, demand  # noqa: E402
from direct import initial  # noqa: E402


def check(data, info, case, line):
    scale, m, e, c, edges = data
    low = len(edges)
    R = Q(info["R"])
    shape = {int(k): Q(v, 100000) for k, v in info["shape_1e5"].items()}
    if case == "support":
        ids = [i for i in range(low) if not c[i]]

        def sub(q):
            return shape.get(q, 0)
    else:
        sector, cut = map(int, case.split("."))

        def select(i):
            if sector in (8, 9):
                return e[i] > cut and e[i] % 2 == sector - 8
            if cut in (3, 7):
                return (not c[i]) and i != cut
            return c[i] == sector and e[i] > cut

        ids = [i for i in range(low) if select(i)]

        def sub(q):
            return Q(info["levels_1e3"][case], 1000)

    P = [(Q(i, 4) + Q(4469, 1000) * R * R - sub(i)) / R for i in range(max(e) + 1)]
    L = [(Q(i, 4) + Q(255393, 50000)) * Q(50, 53) for i in range(max(e) + 1)]
    demand(Q(255393, 50000) == 54 * Q(9459, 10**5), "constant")
    den = lcm(scale, *(p.denominator for p in P + L))
    a, b = ([int(den * x) for x in u] for u in (P, L))
    k = den // scale
    x = [0] * len(e)
    y = x.copy()
    r, name, *xy = line.split()
    demand(Q(r) == R and name == case, "order")
    for i, pair in zip(ids, xy, strict=True):
        x[i], y[i] = map(int, pair.split(":"))
        demand(0 <= y[i] <= x[i] and x[i] > 0, "weights")
        for j, w in edges[i]:
            if j < low:
                continue
            demand((e[j] - e[i]) % 2 == 0 and 37 <= e[j] <= 62, "contact")
            if case == "support":
                demand(e[i] in shape and e[j] in shape, "neutral")
            x[j] += m[i] * k * w * (x[i] - y[i])
    count = 0
    for j in range(low, len(e)):
        if x[j]:
            factor = m[j] * (a[e[j]] - b[e[j]])
            demand(factor > 0, "positive pivot")
            weight = x[j] // factor + 1
            demand(weight * factor > x[j], "saturation")
            x[j] = weight
            y[j] = 0
            count += 1
    minimum = None
    for i in ids:
        v = m[i] * (a[e[i]] * x[i] ** 2 - b[e[i]] * y[i] ** 2)
        v -= (
            k
            * m[i]
            * sum(
                w * ((x[i] - y[i]) * x[j] if j >= low else x[i] * x[j] - y[i] * y[j])
                for j, w in edges[i]
            )
        )
        demand(v > 0, ("raw", case, i))
        slack = v * R * 10**12 // (den * x[i] ** 2 * m[i])
        minimum = slack if minimum is None else min(minimum, slack)
    print(R, case, len(ids), count, minimum, flush=True)


def run(graph, specs):
    initial(graph)
    data = raw_graph(graph)
    print("R case low high min_floor_x1e12")
    for path in specs:
        info = json.loads(path.read_bytes())
        with gzip.open(path.with_suffix(".gz"), "rt") as f:
            for case, line in zip(("support", *info["levels_1e3"]), f, strict=True):
                check(data, info, case, line)


if __name__ == "__main__":
    run(Path(sys.argv[1]), list(map(Path, sys.argv[2:])))
