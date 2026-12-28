"""Lower support on the orthogonal complement of the vacuum and plaquette columns."""

from fractions import Fraction as Q
from pathlib import Path
from functools import cache
from math import isqrt
import csv
import gzip

HERE = Path(__file__).resolve().parent
STAR = Q("1.5")
BETA = 24 * Q(".30931")
CUT = 44


def need(test, *args):
    if not test:
        raise ArithmeticError(args)


@cache
def graph():
    with gzip.open(HERE / "graph.txt.gz", "rt") as f:
        n, N, count, scale = map(int, next(f).split())
        mass = []
        q = []
        for i in range(N):
            j, m, s, e, k, *w = map(int, next(f).split())
            need(
                i == j and m > 0 and s == 0 and e % 2 == 0 and (i < n) == (e <= CUT) and k == len(w),
                "state",
            )
            need((e == 0) == (i == 0) and e >= 3 * k, "vacuum")
            mass.append(m)
            q.append(e)
        rows = [{} for _ in range(n)]
        for _ in range(count):
            i, j, t = map(int, next(f).split())
            need(0 <= i < n and 0 <= j < N and t > 0 and j not in rows[i], "transition")
            rows[i][j] = t
        need(not f.read(), "trailing")
    need(scale > 0 and mass[0] == 1 and len(rows[0]) == 1, "zero")
    (face,) = rows[0]
    need(mass[face] == 24 and q[face] == 12 and rows[0][face] == 12 * scale, "single face")
    for i, line in enumerate(rows):
        for j, t in line.items():
            z, b = divmod(t * mass[i], mass[j])
            need(not b and (j >= n or rows[j][i] == z), "balance")
    active = [i for i in range(1, n) if i != face]
    return scale, mass, q, rows, active


# If both legs go up, sqrt(2/3) <= 8165/10000. Each bond shares
# the deficit among one, two, three, or four eligible corners.
UNIT = 12 * 10000


@cache
def corners():
    _, m, _, rows, _ = graph()
    out = [[] for _ in rows]
    seen = {}
    need(3 * 8165**2 >= 2 * 10000**2, "square")
    with gzip.open(HERE / "corners.gz", "rt") as f:
        for line in f:
            i, j, t, k, *triples = map(int, line.split())
            need(
                0 <= i < len(rows)
                and 0 <= j < len(m)
                and t > 0
                and 1 <= k <= 4
                and len(triples) == 3 * k,
                "bond",
            )
            seen[i, j] = seen.get((i, j), 0) + t
            need(seen[i, j] <= rows[i][j], "excess")
            sites = set()
            for x, p, s in zip(triples[0::3], triples[1::3], triples[2::3], strict=True):
                need(0 <= x < 8 and x not in sites and p in (0, 1, 2) and s in (-2, 0, 2), "corner")
                sites.add(x)
                a, b = {-2: (0, 10000), 0: (10000, 0), 2: (0, 1835)}[s]
                out[i].append((j, x, p, t * (12 // k) * a, t * (12 // k) * b))
    return out


def credit(row, x, y, i):
    blocks = {}
    for j, v, k, a, b in row:
        z = x[i] * x[j] - y[i] * y[j]
        u = blocks.setdefault(v, [0, 0, 0, 0])
        u[k] += (a - b) * z
        u[3] += (a + b) * z
    reward = 0
    for a, b, c, s in blocks.values():
        r = a * a + b * b + c * c - a * b - b * c - c * a
        need(0 <= r <= s * s, "spectrum")
        reward += s - (isqrt(r - 1) + 1 if r else 0)
    return reward // (2 * UNIT)


def parameters():
    with (HERE / "bounds.csv").open() as f:
        for row in csv.DictReader(f):
            yield tuple(Q(row[k]) for k in ("lambda", "floor", "gain"))


def read(path=None):
    with gzip.open(path or HERE / "support.gz", "rt") as f:
        for key, line in zip(parameters(), f, strict=True):
            lam, a, g, *pairs = line.split()
            need(key == tuple(map(Q, (lam, a, g))), "parameters")
            yield key, [tuple(map(int, z.split(":"))) for z in pairs]


def diagonal(key, h):
    lam, a, g = key
    return h + 24 * a - g * max(0, h - 11), lam * (h + BETA) / STAR


def verify(key, pairs):
    lam, a, g = key
    scale, m, q, rows, active = graph()
    n = len(rows)
    need(0 < lam < STAR and g >= 0 and a > 0, "parameters", key)
    diag = [diagonal(key, Q(j, 4)) for j in range(max(q) + 1)]
    d = [(u - v) * scale // lam for u, v in diag]
    need(d[CUT + 2] > 0 and 1 - lam / STAR >= g, "all higher levels")
    p = [u * scale // lam for u, _ in diag]
    w = [-(-v * scale // lam) for _, v in diag]
    x = [0] * len(q)
    y = x.copy()
    flows = x.copy()
    for i, (u, v) in zip(active, pairs, strict=True):
        need(u > 0 and 0 <= v <= u, "order")
        x[i], y[i] = u, v
        for j, t in rows[i].items():
            if j >= n:
                flows[j] += (u - v) * m[i] * t
    touched = 0
    for j in range(n, len(q)):
        if not flows[j]:
            continue
        b = m[j] * d[q[j]]
        need(b > 0, "high")
        x[j] = y[j] = flows[j] // b + 1
        need(x[j] * b > flows[j], "back")
        touched += 1
    gains = corners()
    margins = []
    bare = []
    for i in active:
        z = p[q[i]] * x[i] ** 2 - w[q[i]] * y[i] ** 2
        for j, t in rows[i].items():
            z -= t * (x[i] * x[j] - y[i] * y[j])
        bare.append(z * lam * 10**12 // (scale * x[i] ** 2))
        z += credit(gains[i], x, y, i)
        need(z > 0, "low", key, i, z)
        margins.append(z * lam * 10**12 // (scale * x[i] ** 2))
    return len(active), touched, min(bare), min(margins)


if __name__ == "__main__":
    print("lambda floor gain low high min_raw_x1e12 min_slack_x1e12")
    for key, pairs in read():
        print(*key, *verify(key, pairs), flush=True)
