"""Independent integer audit using every high vertex and the original forward bonds."""

from pathlib import Path
from fractions import Fraction as Q
import csv
import gzip
import sys

ROOT = Path(__file__).resolve().parent


def demand(t, *args):
    if not t:
        raise ValueError(args)


def raw_graph(src):
    with Path(src).open() as inp:
        n, N, m, scale = map(int, next(inp).split())
        sizes = []
        levels = bytearray()
        charges = bytearray()
        for j in range(N):
            k, size, s, e, rest = next(inp).split(maxsplit=4)
            demand(int(k) == j and ((0 < int(e) <= 36) == (j < n)) and int(size) > 0, "label", j)
            sizes.append(int(size))
            levels.append(int(e))
            charges.append(int(s))
        rows = [[] for _ in range(n)]
        for _ in range(m):
            i, j, v = map(int, next(inp).split())
            demand(
                i < n and charges[i] == charges[j] and v > 0 and v * sizes[i] % sizes[j] == 0,
                "bond",
                i,
                j,
            )
            rows[i].append((j, v))
        demand(not inp.read(), "trailing")
    return scale, sizes, levels, charges, rows


def run(data, r, which, x, low):
    scale, m, e, c, rows = data
    border = len(rows)

    def include(i):
        if which == "first":
            return c[i] == 1
        if which == "slope":
            return c[i] == 0
        return e[i] > {"other": 6, "bulk": 12, "gt24": 24, "gt27": 27}[which]

    def factor(q):
        if q >= 37:
            return 1000
        a, b = (1, 2)
        if which == "other" and r < Q(16, 25):
            a, b = 3, 5
        if which == "first":
            a, b = 4, 5
        v = int(1000 * (q / 37) ** (a / b))
        target = 1000**b * q**a
        while v**b * 37**a > target:
            v -= 1
        demand(v**b * 37**a <= target < (v + 1) ** b * 37**a, "root")
        return v

    # Work in units of r/(scale*10^6) and round every diagonal down.
    def diagonal(q):
        subtract = x if which != "slope" else x * Q(q, 4) + Q(61, 1000) * max(0, q - 37)
        return (
            scale
            * (
                10**6 * ((Q(q, 4) - subtract) / r + Q(223, 50) * r)
                - (Q(5 * q, 18) + Q(29229, 5000)) * factor(q) ** 2
            )
        ) // 1

    d = [diagonal(q) for q in range(max(e) + 1)]
    f = [factor(q) for q in range(37)]
    demand(d[38] > d[37] > 0, "omitted")
    active = [i for i in range(border) if include(i)]
    w = [0] * len(m)
    back = [0] * len(m)
    for i, t in zip(active, low, strict=True):
        demand(t > 0 and d[e[i]] > 0, "witness", i)
        w[i] = t
        # Accumulate the reverse row times its orbit size.
        multiplier = t * m[i] * 1000 * (1000 - f[e[i]])
        for j, b in rows[i]:
            if j >= border:
                back[j] += b * multiplier
    touched = 0
    for j in range(border, len(m)):
        if not back[j]:
            continue
        w[j] = back[j] // (d[e[j]] * m[j]) + 1
        demand(d[e[j]] * m[j] * w[j] > back[j], "high", j)
        touched += 1
    slack = []
    for i in active:
        a = f[e[i]]
        off = 0
        for j, b in rows[i]:
            if w[j]:
                h = 1000 if j >= border else f[e[j]]
                off += b * w[j] * (10**6 - a * h)
        excess = d[e[i]] * w[i] - off
        demand(excess > 0, "low", r, which, i, excess)
        slack.append(excess * r * 1000 // (scale * w[i]))
    return len(active), touched, min(slack)


def audit(path):
    data = raw_graph(path)
    print("R type target low high slack_floor_1e9")
    with (ROOT / "targets.csv").open() as a, gzip.open(ROOT / "witness.gz", "rt") as b:
        for row in csv.DictReader(a):
            for key in ("first", "other", "bulk", "slope"):
                r, k, x, *low = next(b).split()
                demand(k == key and Q(r) == Q(row["R"]) and Q(x) == Q(row[k]), "target")
                print(r, k, x, *run(data, Q(r), k, Q(x), map(int, low)), flush=True)
        demand(not b.read(), "extra")


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
