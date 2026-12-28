"""Rebuild the comparison matrix from the directed transitions, without eliminating its high rows."""

import sys
import gzip
from fractions import Fraction as Q
from pathlib import Path
from math import lcm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "filters"))
from uncut import raw_graph, demand  # noqa: E402

SPECS = ((Q(1403, 2000), 0, Q(1, 2)), (Q(7, 10), 18, Q(87, 50)), (Q(7, 10), 26, Q(93, 50)))


def verify(graph, entries, ratio, cut, d):
    unit, size, q, sector, edges = graph
    n = len(edges)
    L = len(size)

    def coeff(h):
        cost = ratio * Q(200, 207) * (h + Q(54 * 901013, 10**7))
        if cut:
            diagonal = h + Q(4469, 1000) * ratio**2 - d
        elif h >= Q(37, 4):
            diagonal = cost + d
        else:
            total = h + Q(223, 50) * ratio**2
            gap = Q(2, 25) + Q(7, 600) * (h - 3)
            diagonal = (total - gap - Q(3, 50) * (cost + Q(2, 25) * ratio**2)) * Q(50, 53)
        return diagonal / ratio, cost / ratio

    cap = max(q)
    demand(cap <= 62, "high coverage")
    table = [coeff(Q(j, 4)) for j in range(cap + 1)]
    unit2 = lcm(unit, *(x.denominator for pair in table for x in pair))
    scaled = unit2 // unit
    a = [int(x * unit2) for x, y in table]
    b = [int(y * unit2) for x, y in table]
    demand(min(a[i] - b[i] for i in range(37, cap + 1)) > 0, "positive contacts")
    used = [i for i in range(n) if (q[i] > cut if cut else sector[i] == 0)]
    demand(cut or min(q[i] for i in used) >= 12, "first neutral level")
    x = [0] * L
    y = x.copy()
    for i, pair in zip(used, entries, strict=True):
        x[i], y[i] = map(int, pair.split(":"))
        demand(x[i] > 0 and 0 <= y[i] <= x[i], "pair", i)
        for j, w in edges[i]:
            if j >= n:
                # Reconstruct the reverse edge from its multiplicity.
                v, r = divmod(w * size[i], size[j])
                demand(v > 0 and r == 0, "orbit", i, j)
                y[j] += v * (x[i] - y[i]) * scaled
    high = 0
    for j in range(n, L):
        if not y[j]:
            continue
        diff = a[q[j]] - b[q[j]]
        value = y[j] // diff + 1
        demand(diff * value > y[j], "high row", j)
        x[j] = y[j] = value
        high += 1
    minimum = None
    for i in used:
        margin = a[q[i]] * x[i] ** 2 - b[q[i]] * y[i] ** 2
        for j, w in edges[i]:
            margin -= w * scaled * (x[i] * x[j] - y[i] * y[j])
        demand(margin > 0, "low row", i)
        frac = margin * ratio * 10**12 // (unit2 * x[i] ** 2)
        minimum = frac if minimum is None else min(frac, minimum)
    print(ratio, cut, d, len(used), high, minimum, flush=True)


def run(src, path=HERE / "pairs.gz"):
    raw = raw_graph(src)
    print("R cut level low high floor_slack_x1e12")
    with gzip.open(path, "rt") as f:
        for spec, row in zip(SPECS, f, strict=True):
            r, c, d, *pairs = row.split()
            demand((Q(r), int(c), Q(d)) == spec, "cases")
            verify(raw, pairs, *spec)


if __name__ == "__main__":
    run(*sys.argv[1:])
