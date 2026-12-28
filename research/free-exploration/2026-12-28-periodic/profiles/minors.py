"""Check the strict separation via the original graph and Sylvester's criterion."""

import gzip
from collections import defaultdict
from fractions import Fraction as F
import sys
from flint import fmpq as Q, fmpq_mat
from original import HERE, raw_graph, verify_raw, demand


def negative(graph, pairs, r, kind, t):
    S, m, e, charge, rows = graph
    low = len(rows)
    it = iter(pairs)
    fixed = {}
    for i in range(low):
        if kind == "ramp" and charge[i]:
            continue
        u, v = map(int, next(it).split(":"))
        if charge[i] == 0:
            fixed[i] = u, v
    demand(not list(it), "trailing")
    keys = sorted(set(e[i] for i in fixed))
    n = len(keys)
    D = [[0] * (n + 1) for _ in range(n + 1)]
    rate = r / S

    def w(q):
        return r * (Q(q, 4) + Q(54 * 12444, 100000))

    def p(q):
        free = Q(q, 4)
        if kind == "gap":
            return free + Q(4483, 1000) * r * r - t
        if q >= 37:
            return free + Q(223, 50) * r * r - Q(37, 4) * t - (1 - r) * Q(q - 37, 4)
        return free * (1 - t) + Q(223, 50) * r * r

    # Express the negative of the uneliminated comparison as a quadratic form
    # in eleven level multipliers and the constant coordinate (last).
    A = defaultdict(int)
    C = defaultdict(int)
    norm = 0
    low_sum = [[0] * n for _ in range(n)]
    diag = [0] * n
    for i, (x, y) in fixed.items():
        b = keys.index(e[i])
        mass = m[i] * x * x
        norm += mass
        diag[b] += mass
        for j, v in rows[i]:
            if j < low:
                demand(j in fixed, "charge")
                low_sum[b][keys.index(e[j])] += m[i] * x * v * fixed[j][0]
            else:
                demand((m[i] * v) % m[j] == 0, "orbit")
                a = m[i] * v // m[j]
                A[j] += a * x
                C[j] += a * (x - y)
    for b, q in enumerate(keys):
        D[b][b] += diag[b] * w(q)
        D[n][n] -= diag[b] * p(q)
        for j, u in enumerate(low_sum[b]):
            D[b][j] -= rate * u
            D[n][n] += rate * u
    constant = defaultdict(int)
    for j, z in C.items():
        constant[e[j]] += m[j] * z * (2 * A[j] - z)
    for q, v in constant.items():
        demand(p(q) > w(q), "omitted")
        D[n][n] += rate**2 * v / (p(q) - w(q))
    linear = defaultdict(int)
    for i, (x, _) in fixed.items():
        for j, v in rows[i]:
            if j >= low:
                linear[e[i], e[j]] += x * m[i] * v * C[j]
    for (q, level), v in linear.items():
        b = keys.index(q)
        D[b][n] -= rate**2 * v / (p(level) - w(level))
        D[n][b] = D[b][n]
    demand(all(D[i][j] == D[j][i] for i in range(n + 1) for j in range(n + 1)), "symmetric")
    dets = [fmpq_mat([row[:k] for row in D[:k]]).det() for k in range(1, n + 2)]
    demand(min(dets) > 0, "definite")
    val = -dets[-1] / dets[-2] / norm
    print(r, kind, t, len(fixed), len(A), len(dets), (val * 10**12).ceil(), flush=True)


def main(src):
    graph = raw_graph(src)
    print("R kind target low high positive_minors ceil_max_x1e12")
    with gzip.open(HERE / "pairs.gz", "rt") as f:
        for line in f:
            r, key, x, *data = line.split()
            if key == "gap" and Q(r) == Q(6979, 10000):
                test = F(69794, 100000)
                print("positive", *verify_raw(graph, key, test, F(3, 100000), data))
                negative(graph, data, Q(69794, 100000), key, Q(0))
                negative(graph, data, Q(r), key, Q(x))
            if key == "ramp" and Q(r) in (Q(61, 100), Q(64, 100)):
                negative(graph, data, Q(r), key, Q(x))


if __name__ == "__main__":
    main(sys.argv[1])
