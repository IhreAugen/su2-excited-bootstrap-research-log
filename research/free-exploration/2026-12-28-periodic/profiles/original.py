"""Independent check without Schur compression, from all original directed transitions."""

from fractions import Fraction
import sys
import csv
import gzip
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "filters"))
from uncut import raw_graph, demand  # noqa: E402


def verify_raw(
    graph,
    which,
    r,
    target,
    line,
    *,
    reference=Fraction(1),
    pressure=Fraction(83997, 12500),
    lower=Fraction(4483, 1000),
):
    """pressure is a total upper bound on the negative vacuum energy at reference."""
    scale, size, energy, charge, rows = graph
    border = len(rows)
    ids = []
    for i in range(border):
        if which == "ramp":
            ok = charge[i] == 0
        else:
            ok = energy[i] > {"gap": 0, "gt6": 6, "gt12": 12, "gt27": 27}[which]
        if ok:
            ids.append(i)

    def diagonals(q):
        h = Fraction(q, 4)
        if which == "ramp":
            a = h * (1 - target) + Fraction(223, 50) * r * r
            if q > 37:
                a -= (1 - r / reference - target) * (q - 37) / 4
        else:
            a = h + lower * r * r - target
        return a * scale / r, (h + pressure) * scale / reference

    top = max(energy)
    raw = [diagonals(q) for q in range(top + 1)]
    # Round all diagonal contributions against the desired inequality.
    p = [a // 1 for a, b in raw]
    w = [-(-b // 1) for a, b in raw]
    high = [(a - b) // 1 for a, b in raw]
    demand(min(high[37:]) > 0 and raw[38][0] - raw[38][1] >= raw[37][0] - raw[37][1], "tail")
    x = [0] * len(size)
    y = x.copy()
    flow = x.copy()
    for i, col in zip(ids, line, strict=True):
        a, b = map(int, col.split(":"))
        demand(a > 0 and 0 <= b <= a, "weight")
        x[i], y[i] = a, b
        for j, t in rows[i]:
            if j >= border:
                flow[j] += size[i] * t * (a - b)

    count = 0
    for j in range(border, len(x)):
        if not flow[j]:
            continue
        d = high[energy[j]] * size[j]
        c = flow[j] // d + 1
        demand(c * d > flow[j], "high", j)
        x[j] = y[j] = c
        count += 1

    slacks = []
    for i in ids:
        a = p[energy[i]] * x[i]
        b = w[energy[i]] * y[i]
        for j, t in rows[i]:
            a -= t * x[j]
            b -= t * y[j]
        left = x[i] * a - y[i] * b
        demand(left > 0, "low", which, r, i, left)
        slacks.append(left * 10**12 * r // (scale * x[i] ** 2))
    return len(ids), count, min(slacks)


def main(src, archive=HERE / "pairs.gz"):
    graph = raw_graph(src)
    print("R kind target retained active_high floor_slack_x1e12")
    with (HERE / "targets.csv").open() as a, gzip.open(archive, "rt") as b:
        for row, entry in zip(csv.DictReader(a), b, strict=True):
            r, which, t, *pairs = entry.split()
            u, z = map(Fraction, (r, t))
            demand(
                u == Fraction(row["R"]) and which == row["kind"] and z == Fraction(row["value"]),
                "target",
            )
            print(r, which, t, *verify_raw(graph, which, u, z, pairs), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
