"""A support certificate with one pair of weights per orbit. Integer arithmetic only."""

import csv
import gzip
import sys
from fractions import Fraction as Q
from math import lcm
from pathlib import Path

THIS = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS.parent / "filters"))
from support import read, need  # noqa: E402

BASE = Q("4.46")
LOWER = Q("4.483")
STAR = 54 * Q(".12444")
START = Q(23, 40)


def targets():
    with (THIS / "targets.csv").open() as f:
        for row in csv.DictReader(f):
            r, kind, x = Q(row["R"]), row["kind"], Q(row["value"])
            need(START <= r <= Q(".70") and x > 0 and kind in ("gap", "gt12", "gt27", "ramp"), "target")
            yield r, kind, x


def geometry(case, labels, levels):
    r, kind, t = case

    def p(q):
        h = Q(q, 4)
        if kind == "ramp":
            return h + BASE * r * r - t * min(h, Q(37, 4)) - (1 - r) * max(Q(), h - Q(37, 4))
        return h + LOWER * r * r - t

    def w(q):
        return r * (Q(q, 4) + STAR)

    def keep(s, q):
        if kind == "ramp":
            return s == 0
        return q > {"gap": 0, "gt12": 12, "gt27": 27}[kind]

    need(p(38) - w(38) >= p(37) - w(37) > 0, "infinite tail", case)
    ids = [i for i, (_, s, q) in enumerate(labels) if keep(s, q)]
    energies = {labels[i][2] for i in ids}
    need(ids and min(p(q) for q in energies) > 0, "low", case)
    return (
        ids,
        {q: p(q) for q in energies},
        {q: w(q) for q in energies},
        {q: p(q) - w(q) for q in levels},
    )


def verify(data, case, pairs, *, forms=geometry):
    """Eliminate every attached high orbit. Residual divided by x_i^2 is an energy."""
    scale, labels, rows, levels = data
    used, p, w, d = forms(case, labels, levels)
    a = case[0] / scale
    u = {q: a * a / t for q, t in d.items()}
    den = lcm(*(v.denominator for v in [a, *p.values(), *w.values(), *u.values()]))
    P, W, U = ({q: int(den * v) for q, v in t.items()} for t in (p, w, u))
    A = int(den * a)
    x = [0] * len(labels)
    y = x.copy()
    z = x.copy()
    for i, (m, n) in zip(used, pairs, strict=True):
        need(type(m) is int and type(n) is int and m > 0 and 0 <= n <= m, "pair", i)
        x[i], y[i], z[i] = m, n, m - n
    margins = []
    for i in used:
        e = labels[i][2]
        off = high = 0
        for j, q, b in rows[i]:
            if q:
                high += b * U[q] * z[j]
            else:
                off += b * (x[i] * x[j] - y[i] * y[j])
        diagonal = P[e] * x[i] ** 2 - W[e] * y[i] ** 2
        excess = diagonal - A * off - z[i] * high
        need(excess > 0, "row", case, i, excess)
        margins.append(excess * 10**12 // (den * x[i] * x[i]))
    return len(used), sum(z[i] == 0 for i in used), min(margins), max(x)


def records(path=None):
    with gzip.open(path or THIS / "pairs.gz", "rt") as f:
        for case in targets():
            r, kind, value, *tail = next(f).split()
            need((Q(r), kind, Q(value)) == case, "order")
            yield case, [tuple(map(int, u.split(":"))) for u in tail]
        need(not f.read(), "trailing")


if __name__ == "__main__":
    graph = read()
    print("R kind target rows contact floor_slack_x1e12 max_x")
    for case, pairs in records(*sys.argv[1:]):
        print(*case, *verify(graph, case, pairs), flush=True)
