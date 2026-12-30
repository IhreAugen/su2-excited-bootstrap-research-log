"""Read the high neighbours that occur in the angular tape.
Only for evaluating angular gains. Scalar costs use the entire condensed graph.
"""

from table import setup, job, need, WIDTH
from window_a import authenticate
from collections import defaultdict


def high_neighbors(graph, tape):
    authenticate(graph, WIDTH)
    with graph.open("rb") as f:
        n, N, E, scale = map(int, next(f).split())
        with open(tape, "rb") as p:
            take = {int(row.split()[1]) for row in p}
        take = {j for j in take if j >= n}
        m = {}
        q = {}
        for i in range(N):
            line = next(f)
            if i < n or i in take:
                j, u, s, h, _ = line.split(maxsplit=4)
                need(
                    int(j) == i and int(u) > 0 and (int(h) <= WIDTH) == (i < n), "graph"
                )
                m[i] = int(u)
                q[i] = int(h)
        rows = defaultdict(list)
        for line in f:
            i, j, w = map(int, line.split())
            if j in take:
                t, r = divmod(m[i] * w, m[j])
                need(r == 0 and t > 0, "inverse")
                rows[j].append((i, t))
        need(set(rows) == take, "all polar neighbours")
    print("angular high neighbours", len(take), flush=True)
    return n, scale, q, rows


def floors(index, x, data):
    n, scale, q, rows = data
    _, e, b = job(index)
    p, N, d = setup(index, set(q[j] for j in rows))
    inv = {h: 1 / (10000 * scale * v) for h, v in d.items()}
    z = {}
    for j, arcs in rows.items():
        if q[j] not in inv:
            continue
        k = 10000 - e if q[j] < WIDTH + 13 else 10000
        r = sum(w * (10000 * x[i][0] - k * x[i][1]) for i, w in arcs if i in x)
        if r > 0:
            u = inv[q[j]]
            z[j] = r * u.numerator // u.denominator
    return z


def factor(i, j, x, high, q, n, cut):
    a, c = x[i]
    if j >= n:
        return (a - c) * high.get(j, 0)
    if j not in x or (
        not cut
        and (
            {i, j} == {0, 4} or ((i in (3, 7) or j in (3, 7)) and max(q[i], q[j]) < 32)
        )
    ):
        return 0
    b, d = x[j]
    return a * b - c * d
