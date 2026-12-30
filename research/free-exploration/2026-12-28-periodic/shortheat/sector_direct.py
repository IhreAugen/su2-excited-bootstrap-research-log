"""Recheck the compressed supports on all original edges, including
every high neighbour. Optional new C++ geometry and angular checks.
"""

from pathlib import Path
import hashlib
from math import ceil, floor
from fractions import Fraction as Q
from tempfile import TemporaryDirectory
from sector_rows import HERE, records
from uncut import raw_graph, demand


def verify_graph(file):
    with file.open("rb") as f:
        check = hashlib.file_digest(f, "sha256").hexdigest()
    demand(
        check == "52a07481e323ae91c5792719c3d6b60854887b6aa0a1aac199073f8dad9d8e13",
        "full graph",
    )
    with file.open() as f:
        n, m, e, t = map(int, next(f).split())
        prefix = (HERE / "anchors36.txt").read_text()
        demand("".join(next(f) for _ in range(370)) == prefix, "target labels")
        demand(int(next(f).split()[4]) == 9, "end of prefix")
    print("PASS raw graph", n, m, e, t, "and labels through eight slots", flush=True)
    return raw_graph(file)


def run(data, trial, pairs):
    unit, size, level, flux, rows = data
    n = len(rows)
    sector, cut, mode, k, reduction = trial
    used = [i for i in range(n) if flux[i] == sector and level[i] > cut]
    # The rotation orbits of pure square excitations in this geometry.
    small = {3, 7}

    def changed(i, j):
        pair = {i, j}
        if pair == {0, 4}:
            return True
        return len(pair & small) == 1 and not (pair & {104, 349})

    X = dict(zip(used, pairs, strict=True))
    flow = {}
    for i, (x, y) in X.items():
        if x == y:
            continue
        for j, w in rows[i]:
            if j >= n:
                flow[j] = flow.get(j, 0) + (x - y) * size[i] * w
    table = []
    for e in range(max(level) + 1):
        p = unit * Q(e * 25000 + 447000 - k, 100000)
        ref = unit * (Q(e, 4) + Q(510786, 100000)) * 50 / 53
        table.append((floor(p), ceil(ref), floor(p - ref)))
    demand(table[37][2] > 0 and table[38][2] > table[37][2], "all higher spins")
    high = {}
    for j, g in flow.items():
        den = size[j] * table[level[j]][2]
        high[j] = g // den + 1
        demand(den * high[j] > g, "inflow")
    margin = None
    for i, (x, y) in X.items():
        p, w, _ = table[level[i]]
        score = 100000 * (p * x * x - w * y * y)
        for j, c in rows[i]:
            if j >= n:
                score -= 100000 * c * high.get(j, 0) * (x - y)
            elif j in X:
                u, v = X[j]
                r = reduction if changed(i, j) else 100000
                score -= r * c * (x * u - y * v)
        demand(score > 0, trial, "low row", i, score)
        val = score * 10**12 // (100000 * unit * x * x)
        if margin is None or val < margin:
            margin = val
    print(sector, cut, mode, k, len(X), len(high), margin, flush=True)


def direct(path):
    graph = verify_graph(path)
    print("charge cut nu target #low #high slack_floor_x1e12")
    for trial, pairs in records():
        run(graph, trial, pairs)
    print("PASS high orbit inflows and rounded diagonal bounds")


def main():
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, help="Use an existing uncompressed graph36")
    p.add_argument("--channels", action="store_true")
    opt = p.parse_args()
    import rebuild

    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        if opt.raw:
            raw = opt.raw.resolve()
            rebuild.compare(raw, d)
        else:
            raw = rebuild.run(d, False)
        if opt.channels:
            rebuild.channels(d, raw)
        direct(raw)


if __name__ == "__main__":
    main()
